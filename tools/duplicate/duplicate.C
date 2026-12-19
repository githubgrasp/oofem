#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <set>
#include <regex>
#include <algorithm>
#include <map>  
#include <random>
#include <limits>

using namespace std;


#include <cmath>
#include <map>


// Helper for 3D vector
struct Vec3 {
    double x, y, z;

    Vec3(double x=0, double y=0, double z=0) : x(x), y(y), z(z) {}

    Vec3 operator-(const Vec3& other) const {
        return Vec3(x - other.x, y - other.y, z - other.z);
    }

    Vec3 operator+(const Vec3& other) const {
        return Vec3(x + other.x, y + other.y, z + other.z);
    }

    Vec3 operator/(double val) const {
        return Vec3(x / val, y / val, z / val);
    }

    Vec3 operator*(double val) const {
        return Vec3(x * val, y * val, z * val);
    }

    double dot(const Vec3& o) const {
        return x * o.x + y * o.y + z * o.z;
    }

    Vec3 cross(const Vec3& o) const {
        return Vec3(y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x);
    }

    double norm() const {
        return std::sqrt(x*x + y*y + z*z);
    }

    Vec3 normalized() const {
        double n = norm();
        return (n == 0) ? Vec3(0, 0, 0) : (*this) / n;
    }
};




struct LinkInfo {
    int id;
    int originalNodeId;
    int newNodeId;
    double diameter;      // user-defined
    double length;        // computed from neighboring elements
    Vec3 dirVector;       // averaged normal vector
    int crossSect = 4;    // default bond section; overridable per zone (--zone-mat)
    int mat = 4;          // default bond material; overridable per zone (--zone-mat)
};

// intelpoint record for a bond link: duplicate (concrete side) first, bar node
// second, area = bar perimeter x tributary length, normal = bar direction.
static string intelPointRecord(const LinkInfo &link) {
    ostringstream oss;
    char area[32];
    snprintf(area, sizeof(area), "%.6e", M_PI * link.diameter * link.length);
    oss << "intelpoint " << link.id
        << " nodes 2 " << link.newNodeId << " " << link.originalNodeId
        << " crossSect " << link.crossSect << " mat " << link.mat
        << " area " << area
        << " normal 3 " << link.dirVector.x << " " << link.dirVector.y << " " << link.dirVector.z;
    return oss.str();
}



struct NodeEntry {
    int id;
    string line;
};

struct ElementEntry {
    int id;
    string type;
    string line;
};

string formatRanges(const vector<int> &ids) {
    if (ids.empty()) return "";

    vector<int> sorted = ids;
    sort(sorted.begin(), sorted.end());

    stringstream ss;
    ss << "elementranges {";
    int start = sorted[0], prev = sorted[0];

    for (size_t i = 1; i < sorted.size(); ++i) {
        if (sorted[i] == prev + 1) {
            prev = sorted[i];
        } else {
            ss << "(" << start << " " << prev << ") ";
            start = prev = sorted[i];
        }
    }
    ss << "(" << start << " " << prev << ")}";
    return ss.str();
}


// A geometric band along one axis that overrides the bond link's cross-section /
// material. Mirrors the interface tool's --zone-mat: used to model a debonded
// (zero-bond) sleeve over a portion of the bar while keeping the link element so
// the bar stays laterally constrained. First matching zone wins.
struct ZoneMat {
    char axis;       // 'x','y','z'
    double lo, hi;   // inclusive coordinate band
    int crossSect;
    int mat;
};

// ---------------------------------------------------------------------------
// 2D mode
//
// Input: an OOFEM record file in which the bars are truss2d or lattice2d
// (frame) elements on ordinary nodes, e.g. straight from t3d2oofem. The file is expected in the
// usual order: header record with ndofman/nelem, then ndofman node records,
// then nelem element records, then everything else (cross sections,
// materials, BCs, time functions, extractor block). That order is kept.
//
// For every bar node (truss2d or lattice2d bars) the tool
//   - adds a duplicated, fully hanging node at the same position (doftype
//     2 2 2), which carries the displacement of the host continuum element,
//     and
//   - joins the duplicate and the bar node with an intelpoint element
//     (slip along the bar, lateral stiffness across it).
// The bar node itself stays an ordinary node. The link only uses the
// translations, so a lattice2d bar node keeps its rotation free of the link.
// ---------------------------------------------------------------------------

static string lowerCase(string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    return s;
}

static bool isRecord(const string &line) {
    size_t p = line.find_first_not_of(" \t\r");
    return p != string::npos && line[p] != '#';
}

// 2 for a plane stress/strain domain record, 3 otherwise.
static int detectDimension(const vector<string> &lines) {
    for (const string &l : lines) {
        istringstream iss(l);
        string kw, type;
        iss >> kw >> type;
        if (lowerCase(kw) == "domain") {
            type = lowerCase(type);
            return (type.rfind("2d", 0) == 0 || type == "planestrain") ? 2 : 3;
        }
    }
    return 3;
}

static int run2D(const vector<string> &lines, ofstream &outfile, const vector<ZoneMat> &zones,
                 double diameter, int bondCS, int bondMat) {
    // header: locate ndofman / nelem
    int header = -1, nDofMan = 0, nElem = 0;
    for (size_t i = 0; i < lines.size(); ++i) {
        if (lines[i].find("ndofman") != string::npos && lines[i].find("nelem") != string::npos) {
            istringstream iss(lines[i]);
            string tok;
            while (iss >> tok) {
                if (tok == "ndofman") iss >> nDofMan;
                else if (tok == "nelem") iss >> nElem;
            }
            header = (int)i;
            break;
        }
    }
    if (header < 0) {
        cerr << "Error: no record with ndofman and nelem found." << endl;
        return 1;
    }

    // classify the records that follow the header
    struct NodeRec { int line; int id; string kw; vector<string> coords; };
    vector<NodeRec> nodeRecs;
    vector<int> elemLines;
    unordered_map<int, size_t> nodeIndex;   // node id -> index in nodeRecs
    int maxNodeId = 0, maxElemId = 0, lastNodeLine = -1, lastElemLine = -1;
    int count = 0;
    for (size_t i = header + 1; i < lines.size() && count < nDofMan + nElem; ++i) {
        if (!isRecord(lines[i])) continue;
        istringstream iss(lines[i]);
        string kw;
        int id;
        iss >> kw >> id;
        if (count < nDofMan) {
            NodeRec r{(int)i, id, lowerCase(kw), {}};
            string tok;
            while (iss >> tok) {
                if (lowerCase(tok) == "coords") {
                    int n;
                    iss >> n;
                    for (int k = 0; k < n; ++k) { iss >> tok; r.coords.push_back(tok); }
                    break;
                }
            }
            if (r.coords.size() < 2) {
                cerr << "Error: node " << id << " has no coords." << endl;
                return 1;
            }
            nodeIndex[id] = nodeRecs.size();
            nodeRecs.push_back(r);
            maxNodeId = max(maxNodeId, id);
            lastNodeLine = (int)i;
        } else {
            elemLines.push_back((int)i);
            maxElemId = max(maxElemId, id);
            lastElemLine = (int)i;
        }
        ++count;
    }
    if (count < nDofMan + nElem) {
        cerr << "Error: expected " << nDofMan << " nodes and " << nElem << " elements, found "
             << count << " records." << endl;
        return 1;
    }

    auto coordOf = [&](int id) {
        const auto &c = nodeRecs[nodeIndex.at(id)].coords;
        return Vec3(std::stod(c[0]), std::stod(c[1]), c.size() > 2 ? std::stod(c[2]) : 0.0);
    };

    // bar elements: truss2d or lattice2d (frame). Collect node order, directions and lengths.
    vector<int> barNodes;   // in order of first appearance
    unordered_map<int, vector<Vec3>> nodeDirs;
    unordered_map<int, vector<double>> nodeLengths;
    for (int li : elemLines) {
        istringstream iss(lines[li]);
        string kw, tok;
        int id;
        iss >> kw >> id;
        if (lowerCase(kw) != "truss2d" && lowerCase(kw) != "lattice2d") continue;
        int n1 = 0, n2 = 0;
        while (iss >> tok) {
            if (lowerCase(tok) == "nodes") { int n; iss >> n >> n1 >> n2; break; }
        }
        if (!nodeIndex.count(n1) || !nodeIndex.count(n2)) {
            cerr << "Error: " << kw << " " << id << " refers to an unknown node." << endl;
            return 1;
        }
        Vec3 d = coordOf(n2) - coordOf(n1);
        for (int n : {n1, n2}) {
            if (!nodeDirs.count(n)) barNodes.push_back(n);
            nodeDirs[n].push_back(d.normalized());
            nodeLengths[n].push_back(d.norm());
        }
    }
    if (barNodes.empty()) {
        cerr << "Error: no truss2d or lattice2d elements found." << endl;
        return 1;
    }

    // one duplicated node and one link per bar node
    vector<LinkInfo> links;
    int nextNode = maxNodeId, nextElem = maxElemId;
    for (int n : barNodes) {
        LinkInfo link;
        link.id = ++nextElem;
        link.originalNodeId = n;
        link.newNodeId = ++nextNode;
        link.diameter = diameter;
        link.crossSect = bondCS;
        link.mat = bondMat;

        Vec3 dir;
        double len = 0.;
        for (const Vec3 &d : nodeDirs[n]) dir = dir + d;
        for (double l : nodeLengths[n]) len += l;
        size_t k = nodeDirs[n].size();
        link.dirVector = (dir / (double)k).normalized();
        link.length = len / (double)k;
        if (k == 1) link.length *= 0.5;   // bar end: half the adjacent element

        Vec3 c = coordOf(n);
        for (const auto &z : zones) {
            double v = (z.axis == 'x') ? c.x : (z.axis == 'y') ? c.y : c.z;
            if (v >= z.lo && v <= z.hi) {
                link.crossSect = z.crossSect;
                link.mat = z.mat;
                break;
            }
        }
        links.push_back(link);
    }

    // write
    for (int i = 0; i < (int)lines.size(); ++i) {
        const string &line = lines[i];
        if (i == header) {
            istringstream iss(line);
            ostringstream oss;
            string tok;
            while (iss >> tok) {
                if (tok == "ndofman") { int v; iss >> v; oss << tok << " " << nDofMan + links.size() << " "; }
                else if (tok == "nelem") { int v; iss >> v; oss << tok << " " << nElem + links.size() << " "; }
                else oss << tok << " ";
            }
            outfile << oss.str() << "\n";
            continue;
        }

        outfile << line << "\n";

        if (i == lastNodeLine) {
            for (const auto &link : links) {
                const auto &c = nodeRecs[nodeIndex.at(link.originalNodeId)].coords;
                outfile << "hangingnode " << link.newNodeId << " coords " << c.size();
                for (const string &v : c) outfile << " " << v;
                outfile << " doftype 2 2 2\n";
            }
        }
        if (i == lastElemLine) {
            for (const auto &link : links) {
                outfile << intelPointRecord(link) << "\n";
            }
        }
    }
    return 0;
}

int main(int argc, char *argv[]) {
    if (argc < 3) {
        cerr << "Usage: " << argv[0]
             << " inputfile outputfile [--2d | --3d] [--diameter <d>] [--bond <cs> <mat>]"
             << " [--link latticelink3d|intelpoint|latticespoke3d] [--spokes <n>] [--spoke-nu <nu>]"
             << " [--spoke-phase fixed <deg> | random <seed> | golden <deg>] [--bar-cs <cs>]..."
             << " [--zone-mat <axis> <lo> <hi> <cs> <mat>]..." << endl;
        return 1;
    }

    ifstream infile(argv[1]);
    ofstream outfile(argv[2]);

    if (!infile.is_open() || !outfile.is_open()) {
        cerr << "Failed to open input or output file." << endl;
        return 1;
    }

    // --- options ----------------------------------------------------------------
    std::vector<ZoneMat> zones;
    double diameter = 0.016;   // bond diameter written to every link
    int bondCS = 4, bondMat = 4;  // default bond section / material
    int forceDim = 0;          // 0 = detect from the domain record, 2 or 3 = forced
    std::string linkType = "latticelink3d";  // 3D link element (--link)
    int nSpokes = 4;                 // links per bar node (--spokes, latticespoke3d only)
    double spokeNu = 0.;             // Poisson ratio of the bar (--spoke-nu, latticespoke3d only)
    std::string spokePhase = "fixed";  // fixed | random | golden (--spoke-phase)
    double spokePhase0 = 0.;         // start angle [deg] (fixed, golden)
    unsigned spokeSeed = 1;          // random generator seed (random)
    std::set<int> barCS;             // --bar-cs: only bars with these cross sections (3D)
    for (int a = 3; a < argc; ++a) {
        std::string opt = argv[a];
        if (opt == "--diameter") {
            if (a + 1 >= argc) {
                cerr << "Error: --diameter needs <d>" << endl;
                return 1;
            }
            diameter = std::stod(argv[++a]);
        } else if (opt == "--bond") {
            if (a + 2 >= argc) {
                cerr << "Error: --bond needs <cs> <mat>" << endl;
                return 1;
            }
            bondCS = std::stoi(argv[++a]);
            bondMat = std::stoi(argv[++a]);
        } else if (opt == "--link") {
            if (a + 1 >= argc) {
                cerr << "Error: --link needs latticelink3d, intelpoint or latticespoke3d" << endl;
                return 1;
            }
            linkType = lowerCase(argv[++a]);
            if (linkType == "bondlink3dtruss") {
                // removed from OOFEM; intelpoint is the drop-in replacement
                cerr << "Warning: bondlink3dtruss was removed from OOFEM, writing intelpoint instead" << endl;
                linkType = "intelpoint";
            }
            if (linkType != "latticelink3d" && linkType != "intelpoint" && linkType != "latticespoke3d") {
                cerr << "Error: --link must be latticelink3d, intelpoint or latticespoke3d" << endl;
                return 1;
            }
        } else if (opt == "--spokes") {
            if (a + 1 >= argc) {
                cerr << "Error: --spokes needs <n>" << endl;
                return 1;
            }
            nSpokes = std::stoi(argv[++a]);
            if (nSpokes < 3) {
                cerr << "Error: --spokes needs at least 3 links" << endl;
                return 1;
            }
        } else if (opt == "--spoke-nu") {
            if (a + 1 >= argc) {
                cerr << "Error: --spoke-nu needs a value" << endl;
                return 1;
            }
            spokeNu = std::stod(argv[++a]);
        } else if (opt == "--spoke-phase") {
            if (a + 2 >= argc) {
                cerr << "Error: --spoke-phase needs fixed <deg>, random <seed> or golden <deg>" << endl;
                return 1;
            }
            spokePhase = lowerCase(argv[++a]);
            if (spokePhase == "random") {
                spokeSeed = (unsigned) std::stoul(argv[++a]);
            } else if (spokePhase == "fixed" || spokePhase == "golden") {
                spokePhase0 = std::stod(argv[++a]);
            } else {
                cerr << "Error: --spoke-phase must be fixed, random or golden" << endl;
                return 1;
            }
        } else if (opt == "--bar-cs") {
            if (a + 1 >= argc) {
                cerr << "Error: --bar-cs needs <cs>" << endl;
                return 1;
            }
            barCS.insert(std::stoi(argv[++a]));
        } else if (opt == "--2d") {
            forceDim = 2;
        } else if (opt == "--3d") {
            forceDim = 3;
        } else if (opt == "--zone-mat") {
            if (a + 5 >= argc) {
                cerr << "Error: --zone-mat needs <axis> <lo> <hi> <cs> <mat>" << endl;
                return 1;
            }
            ZoneMat z;
            std::string axis = argv[++a];
            z.axis = axis.empty() ? 'z' : axis[0];
            z.lo  = std::stod(argv[++a]);
            z.hi  = std::stod(argv[++a]);
            z.crossSect = std::stoi(argv[++a]);
            z.mat = std::stoi(argv[++a]);
            zones.push_back(z);
        } else {
            cerr << "Unknown option: " << opt << endl;
            return 1;
        }
    }

    // --- 2D mode (plane stress / plane strain): see run2D() -------------------
    {
        vector<string> all;
        string l;
        while (getline(infile, l)) all.push_back(l);
        int dim = forceDim;
        if (dim == 0) dim = detectDimension(all);
        if (dim == 2) return run2D(all, outfile, zones, diameter, bondCS, bondMat);
        infile.clear();
        infile.seekg(0);
    }

    string line;
 unordered_map<int, NodeEntry> nodes;
 unordered_map<int, NodeEntry> hangingNodes;
 unordered_map<int, ElementEntry> elements;

// This stores info for each link between original and duplicated nodes
std::vector<LinkInfo> linkInfos;

    vector<string> preambleLines;

    // All records after the node and element records (cross sections,
    // materials, BCs, functions, comments, extractor block), kept in input
    // order. Set records of the input are dropped: Sets 1-5 are generated.
    vector<string> restLines;

    vector<string> linkLines;

    int nextNodeId = 0;
    int nextElementId = 0;
    bool headerParsed = false;

    while (getline(infile, line)) {
        if (!headerParsed) {
            preambleLines.push_back(line);
            if (line.find("ndofman") != string::npos && line.find("nelem") != string::npos) {
                headerParsed = true;
                continue;
            }
            continue;
        }

        istringstream iss(line);
        string type;
        iss >> type;
        const string ltype = lowerCase(type);

        if (ltype == "node" || ltype == "hangingnode" || ltype == "continuumframenode") {
            int id;
            iss >> id;
            nodes[id] = {id, line};
            nextNodeId = max(nextNodeId, id);
        } else if (ltype == "ltrspace" || ltype == "truss3d" || ltype == "lattice3d"
                   || ltype == "latticecontact3d" || ltype == "intelpoint"
                   || ltype == "latticelink3d" || ltype == "latticespoke3d") {
            // Contacts and links already in the input (e.g. a frictional support plate
            // from interface --free, or tube links) are kept as they are (not bars).
            int id;
            iss >> id;
            elements[id] = {id, ltype, line};
            nextElementId = max(nextElementId, id);
        } else if (ltype == "set") {
            // dropped, Sets 1-5 are generated below
        } else {
            restLines.push_back(line);
        }
    }

    // Bar = truss3d or lattice3d element; with --bar-cs only those cross sections.
    auto isBar = [&](const ElementEntry& e) {
        if (e.type != "truss3d" && e.type != "lattice3d") return false;
        if (barCS.empty()) return true;
        std::istringstream iss(e.line);
        std::string tok;
        while (iss >> tok) {
            if (lowerCase(tok) == "crosssect") {
                int cs;
                iss >> cs;
                return barCS.count(cs) > 0;
            }
        }
        return false;
    };

    std::unordered_map<int, Vec3> nodeCoords;
std::unordered_map<int, std::vector<std::pair<int, Vec3>>> nodeToElementDirs;

// Store node coordinates
for (const auto& [id, node] : nodes) {
    std::istringstream iss(node.line);
    std::string dummy;
    int nodeId;
    double x, y, z;
    iss >> dummy >> nodeId >> dummy >> dummy >> x >> y >> z;
    nodeCoords[nodeId] = Vec3(x, y, z);
}

// Build map: node -> list of (element ID, dir vector)
for (const auto& [id, elem] : elements) {
    if (!isBar(elem)) continue;

    std::istringstream iss(elem.line);
    std::string dummy;
    int eid, n1, n2;
    iss >> dummy >> eid >> dummy >> dummy >> n1 >> n2;

    Vec3 dir = (nodeCoords[n2] - nodeCoords[n1]).normalized();
    nodeToElementDirs[n1].emplace_back(eid, dir);
    nodeToElementDirs[n2].emplace_back(eid, dir);
}


    unordered_map<int, int> duplicatedNodeMap;

// Loop over all truss3d and lattice3d (frame) elements
    for (const auto& [eid, elem] : elements) {
        if (!isBar(elem)) continue;

        std::istringstream iss(elem.line);
        std::string dummy;
        int id, mat, cs, n1, n2;
        iss >> dummy >> id >> dummy >> dummy >> n1 >> n2;

        if (linkType == "latticespoke3d" && elem.type != "lattice3d") {
            cerr << "Error: latticespoke3d needs frame (lattice3d) bars; element " << id
                 << " is " << elem.type << endl;
            return 1;
        }

        for (int origId : {n1, n2}) {
            if (duplicatedNodeMap.count(origId)) continue; // already duplicated

            if (linkType == "latticespoke3d") {
                // The surface nodes are generated after the tributary lengths are known.
                duplicatedNodeMap[origId] = 0;
                LinkInfo link;
                link.id = ++nextElementId;
                link.originalNodeId = origId;
                link.newNodeId = 0;
                link.diameter = diameter;
                link.crossSect = bondCS;
                link.mat = bondMat;
                linkInfos.push_back(link);
                continue;
            }

            int newId = ++nextNodeId;
            duplicatedNodeMap[origId] = newId;

            // Create hanging node based on original node coordinates
            auto coordIt = nodeCoords.find(origId);
            if (coordIt != nodeCoords.end()) {
                Vec3 coord = coordIt->second;

                // intelpoint links only the translations: the duplicate is a
                // hangingnode with u, v, w (any bar type).
                // latticelink3d needs six DOFs per node. Frame (lattice3d) bar: the
                // duplicate is a continuumframenode, whose rotations follow the
                // infinitesimal rotation of the host tetrahedron. Truss bar:
                // hangingnode with the translations embedded only; its rotations stay
                // free and must be fixed in the input, as truss nodes carry no
                // rotational stiffness.
                std::ostringstream newLine;
                if (linkType == "intelpoint")
                    newLine << "hangingnode " << newId
                            << " coords 3 " << coord.x << " " << coord.y << " " << coord.z
                            << " dofType 3 2 2 2";
                else if (elem.type == "lattice3d")
                    newLine << "continuumframenode " << newId
                            << " coords 3 " << coord.x << " " << coord.y << " " << coord.z
                            << " dofType 6 2 2 2 2 2 2";
                else
                    newLine << "hangingnode " << newId
                            << " coords 3 " << coord.x << " " << coord.y << " " << coord.z
                            << " dofType 6 2 2 2 0 0 0";
                if (linkType != "intelpoint")
                    newLine << " dofidmask 6 1 2 3 4 5 6";

                nodes[newId] = {newId, newLine.str()};
            }

            // Add new link element
            LinkInfo link;
            link.id = ++nextElementId;
            link.originalNodeId = origId;
            link.newNodeId = newId;
            link.diameter = diameter; // --diameter, default 0.016
            link.crossSect = bondCS;  // --bond, default 4
            link.mat = bondMat;       // --bond, default 4
            linkInfos.push_back(link);
        }
    }


    for (auto& link : linkInfos) {
        int n1 = link.originalNodeId;

        Vec3 avgDir(0, 0, 0);
        double avgLength = 0.0;
        int count = 0;

        auto it = nodeToElementDirs.find(n1);
        if (it != nodeToElementDirs.end()) {
            for (const auto& [eid, dir] : it->second) {
                const auto& element = elements.at(eid);

                std::istringstream iss(element.line);
                std::string dummy;
                int id, mat, cs, nodeA, nodeB;
                iss >> dummy >> id >> dummy >> dummy >> nodeA >> nodeB;

                if (nodeCoords.count(nodeA) && nodeCoords.count(nodeB)) {
                    Vec3 d = nodeCoords[nodeB] - nodeCoords[nodeA];
                    double len = d.norm();
                    avgDir = avgDir + d.normalized();
                    avgLength += len;
                    count++;
                }
            }
        }

        if (count > 0) {
            avgDir = avgDir / count;
            avgDir = avgDir.normalized();
            avgLength = avgLength / count;

	    // Correction for boundary node (only one adjacent element)
	    if (count == 1) {
	      avgLength *= 0.5;
	    }
	}

        link.dirVector = avgDir;
        link.length = avgLength;
    }



// Section/material of a point: first matching --zone-mat band wins; outside all
// bands keep the --bond default.
auto zoneOf = [&](const Vec3& c, int& cs, int& mat) {
    cs = bondCS;
    mat = bondMat;
    for (const auto& z : zones) {
        double v = (z.axis == 'x') ? c.x : (z.axis == 'y') ? c.y : c.z;
        if (v >= z.lo && v <= z.hi) {
            cs = z.crossSect;
            mat = z.mat;
            return;
        }
    }
};

// With --zone-mat the tributary length of a bar node is made of one half of each
// adjacent bar element. Each half takes the section/material at its midpoint, so a
// zone boundary at a bar node is placed exactly at that node: the node then gets
// one link per material, each with the length of its halves (same duplicate, so the
// lateral stiffness of the node is unchanged). Without --zone-mat nothing changes.
if (!zones.empty()) {
    vector<LinkInfo> split;
    for (auto& link : linkInfos) {
        const Vec3& c = nodeCoords[link.originalNodeId];
        map<pair<int, int>, double> lengthOf;   // (cs, mat) -> tributary length
        auto it = nodeToElementDirs.find(link.originalNodeId);
        if (it != nodeToElementDirs.end()) {
            for (const auto& [eid, dir] : it->second) {
                std::istringstream iss(elements.at(eid).line);
                std::string dummy;
                int id, nodeA, nodeB;
                iss >> dummy >> id >> dummy >> dummy >> nodeA >> nodeB;
                int other = (nodeA == link.originalNodeId) ? nodeB : nodeA;
                Vec3 d = nodeCoords[other] - c;
                int cs, mat;
                zoneOf(c + d / 4., cs, mat);
                lengthOf[{cs, mat}] += 0.5 * d.norm();
            }
        }
        if (lengthOf.empty()) {
            zoneOf(c, link.crossSect, link.mat);
            continue;
        }
        bool first = true;
        for (const auto& [csMat, len] : lengthOf) {
            LinkInfo l = link;
            if (!first) {
                l.id = ++nextElementId;
            }
            l.crossSect = csMat.first;
            l.mat = csMat.second;
            l.length = len;
            if (first) {
                link = l;
            } else {
                split.push_back(l);
            }
            first = false;
        }
    }
    linkInfos.insert(linkInfos.end(), split.begin(), split.end());
}

// latticespoke3d: nSpokes links per bar node, from the bar node to hanging nodes
// on the bar surface (radius d/2) at angles theta_k = phase + 2 pi k / n about the
// bar axis. theta = 0 is the projection of the global x axis on the cross-section
// plane (global y if the bar is nearly parallel to x). The phase per bar node is
// fixed, random (uniform in [0, 2 pi / n), seeded) or advances by the golden angle
// from node to node (bar nodes in ascending id). Each link carries the bond area
// pi d L / n of its bar node; links of different --zone-mat parts of one node share
// the surface nodes.
if (linkType == "latticespoke3d") {
    // Element ids of the links are reassigned: n per LinkInfo.
    int firstLinkId = std::numeric_limits<int>::max();
    for (const auto& link : linkInfos) firstLinkId = std::min(firstLinkId, link.id);
    nextElementId = firstLinkId - 1;

    std::set<int> barNodes;
    for (const auto& link : linkInfos) barNodes.insert(link.originalNodeId);

    std::mt19937 rng(spokeSeed);
    std::uniform_real_distribution<double> uni(0., 2. * M_PI / nSpokes);
    const double golden = M_PI * (3. - std::sqrt(5.));  // 137.5 deg

    std::map<int, std::vector<int>> surfaceNodes;  // bar node -> its n hanging nodes
    int k = 0;
    for (int barNode : barNodes) {
        Vec3 t(0, 0, 0);
        for (const auto& link : linkInfos) {
            if (link.originalNodeId == barNode) {
                t = link.dirVector;
                break;
            }
        }
        if (t.norm() < 1e-12) {
            cerr << "Error: bar node " << barNode << " has no bar direction" << endl;
            return 1;
        }
        Vec3 ref = (std::fabs(t.x) < 0.9) ? Vec3(1, 0, 0) : Vec3(0, 1, 0);
        Vec3 e1 = (ref - t * ref.dot(t)).normalized();
        Vec3 e2 = t.cross(e1).normalized();

        double phase = spokePhase0 * M_PI / 180.;
        if (spokePhase == "random") {
            phase = uni(rng);
        } else if (spokePhase == "golden") {
            phase += k * golden;
        }
        ++k;

        const Vec3& c = nodeCoords[barNode];
        const double r = 0.5 * diameter;
        for (int s = 0; s < nSpokes; ++s) {
            double th = phase + 2. * M_PI * s / nSpokes;
            Vec3 p = c + ( e1 * std::cos(th) + e2 * std::sin(th) ) * r;
            int newId = ++nextNodeId;
            std::ostringstream newLine;
            newLine.precision(10);
            newLine << "hangingnode " << newId
                    << " coords 3 " << p.x << " " << p.y << " " << p.z
                    << " dofType 3 2 2 2";
            nodes[newId] = {newId, newLine.str()};
            surfaceNodes[barNode].push_back(newId);
        }
    }

    std::vector<LinkInfo> spokes;
    for (const auto& link : linkInfos) {
        for (int surf : surfaceNodes[link.originalNodeId]) {
            LinkInfo l = link;
            l.id = ++nextElementId;
            l.newNodeId = surf;
            spokes.push_back(l);
        }
    }
    linkInfos = spokes;

    for (const auto& link : linkInfos) {
        char area[32];
        snprintf(area, sizeof(area), "%.6e", M_PI * link.diameter * link.length / nSpokes);
        // --spoke-nu: the neighbouring bar nodes give the axial strain of the bar
        // (both neighbours, or the only one at the end of a bar).
        std::vector<int> strainNodes;
        if (spokeNu != 0.) {
            for (const auto& [eid, dir] : nodeToElementDirs[link.originalNodeId]) {
                std::istringstream iss(elements.at(eid).line);
                std::string dummy;
                int id, nodeA, nodeB;
                iss >> dummy >> id >> dummy >> dummy >> nodeA >> nodeB;
                strainNodes.push_back(nodeA == link.originalNodeId ? nodeB : nodeA);
            }
            if (strainNodes.empty() || strainNodes.size() > 2) {
                cerr << "Error: --spoke-nu: bar node " << link.originalNodeId << " has "
                     << strainNodes.size() << " neighbours (1 or 2 needed)" << endl;
                return 1;
            }
        }
        std::ostringstream ss;
        ss << "latticespoke3d " << link.id
           << " nodes " << 2 + strainNodes.size() << " " << link.originalNodeId << " " << link.newNodeId;
        for (int n : strainNodes) ss << " " << n;
        ss << " crossSect " << link.crossSect << " mat " << link.mat
           << " area " << area
           << " axis 3 " << link.dirVector.x << " " << link.dirVector.y << " " << link.dirVector.z;
        if (!strainNodes.empty()) ss << " nu " << spokeNu;
        linkLines.push_back(ss.str());
    }

    cerr << "duplicate: latticespoke3d, " << nSpokes << " links per bar node, phase " << spokePhase;
    if (spokePhase == "random") {
        cerr << " seed " << spokeSeed;
    } else {
        cerr << " " << spokePhase0 << " deg";
    }
    cerr << ", " << barNodes.size() << " bar nodes, " << linkInfos.size() << " links" << endl;
}

for (auto& link : linkInfos) {
    if (linkType == "latticespoke3d") {
        break;
    }
    if (linkType == "intelpoint") {
        linkLines.push_back(intelPointRecord(link));
        continue;
    }
    stringstream ss;
    ss << linkType << " " << link.id
       << " nodes 2 " << link.originalNodeId << " " << link.newNodeId
       << " crossSect " << link.crossSect << " mat " << link.mat
       << " length " << link.length
       << " diameter " << link.diameter
       << " dirvector 3 " << link.dirVector.x << " " << link.dirVector.y << " " << link.dirVector.z;
    linkLines.push_back(ss.str());
}


    for (string &line : preambleLines) {
        if (line.find("ndofman") != string::npos && line.find("nelem") != string::npos) {
            istringstream iss(line);
            ostringstream oss;
            string token;
            bool hasNSet = false;
            while (iss >> token) {
                if (token == "ndofman") {
                    oss << token << " " << nodes.size() << " ";
                    iss >> token; // skip old number
                } else if (token == "nelem") {
                    oss << token << " " << elements.size() + linkLines.size() << " ";
                    iss >> token; // skip old number
                } else if (lowerCase(token) == "nset") {
                    // Sets 1-5 are written below; t3d2oofem drops nset from the header
                    oss << token << " 5 ";
                    iss >> token; // skip old number
                    hasNSet = true;
                } else {
                    oss << token << " ";
                }
            }
            if (!hasNSet) oss << "nset 5";
            line = oss.str();  // update the line in preambleLines
            break;
        }
    }

    for (const string &line : preambleLines) {
        outfile << line << "\n";
    }

    // Write node and hanging node entries in order
    map<int, NodeEntry> orderedNodes;
    for (auto &[id, entry] : nodes) orderedNodes[id] = entry;
    for (auto &[id, entry] : hangingNodes) orderedNodes[id] = entry;
    for (auto &[id, entry] : orderedNodes) outfile << entry.line << "\n";

    // Write original elements
    map<int, ElementEntry> orderedElements;
    for (auto &[id, entry] : elements) orderedElements[id] = entry;
    for (auto &[id, entry] : orderedElements) outfile << entry.line << "\n";

    // Write link elements
    for (const string &line : linkLines) outfile << line << "\n";

    // Records after the elements, in input order, up to the last real record.
    // The Sets follow (they are the last records OOFEM reads); trailing
    // comments, such as the extractor block, are written after them.
    size_t lastRecord = 0;
    for (size_t i = 0; i < restLines.size(); ++i) {
        if (isRecord(restLines[i])) lastRecord = i + 1;
    }
    for (size_t i = 0; i < lastRecord; ++i) outfile << restLines[i] << "\n";

    // --- Generate element sets ---
    vector<int> trussOrFrameElems, linkElems, otherElems;

    for (const auto& [id, elem] : elements) {
        if (isBar(elem)) {
            trussOrFrameElems.push_back(id);
        } else {
            otherElems.push_back(id);
        }
    }
    for (const auto& link : linkInfos) {
        linkElems.push_back(link.id);
    }

/* // --- Format set definitions --- */
/*     auto generateSetLine = [](int setId, const string& name, const vector<int>& elems) { */
/*         stringstream ss; */
/*         ss << "Set " << setId << " elementranges " << elems.size(); */
/*         for (int id : elems) ss << " " << id; */
/*         ss << " name " << name; */
/*         return ss.str(); */
/*     }; */

/*     setLines.push_back(generateSetLine(1, "truss_or_frame", trussOrFrameElems)); */
/*     setLines.push_back(generateSetLine(2, "latticelink", linkElems)); */
/*     setLines.push_back(generateSetLine(3, "others", otherElems)); */


    if (!trussOrFrameElems.empty())
        outfile << "Set 1 " << formatRanges(trussOrFrameElems) << "\n";
    if (!linkElems.empty())
        outfile << "Set 2 " << formatRanges(linkElems) << "\n";
    if (!otherElems.empty())
        outfile << "Set 3 " << formatRanges(otherElems) << "\n";

    outfile << "Set 4 nodes 1 9 \n";
    outfile << "Set 5 nodes 1 12 \n";

    for (size_t i = lastRecord; i < restLines.size(); ++i) outfile << restLines[i] << "\n";

    return 0;
}
