#include "converterlistutils.h"
#include "grid.h"
#include "ellipsoid.h"
#include "vertex.h"
#include "curve.h"
#include "surface.h"
#include "region.h"
#include "interfacesphere.h"
#include "sphere.h"
#include "interfacecylinder.h"
#include "cylinder.h"
#include "holedisk.h"
#include "disk.h"
#include "inclusion.h"
#include "fibre.h"
#include "line.h"
#include "octreegridlocalizer.h"
#include "error.h"
#include "floatarray.h"
#include "prism.h"
#include "rect.h"
#include "convertererror.h"
#include <sstream>

#include <map>
#include <unordered_map>
#include <utility>


#ifndef __MAKEDEPEND
 #include <string.h>
 #include <stdarg.h>
 #ifdef HAVE_STRINGS_H
 #endif
 #include <strings.h>
 #include <math.h>
 #include <stdio.h>
 #include <cstdlib>
 #include <ctype.h>
 #include <fstream>
 #include <iostream>
#endif

#define IA 16807
#define IM 2147483647
#define AM ( 1.0 / IM )
#define IQ 127773
#define IR 2836
#define NTAB 32
#define NDIV ( 1 + ( IM - 1 ) / NTAB )
#define EPS 1.2e-7
#define RNMX ( 1.0 - EPS )


struct FaceKey {
    int a, b, c;

    FaceKey() : a(0), b(0), c(0) {}

    FaceKey(int i, int j, int k)
    {
        if ( i > j ) {
            std::swap(i, j);
        }
        if ( j > k ) {
            std::swap(j, k);
        }
        if ( i > j ) {
            std::swap(i, j);
        }
        a = i;
        b = j;
        c = k;
    }

    bool operator < ( const FaceKey &other ) const
    {
        if ( a != other.a ) {
            return a < other.a;
        }
        if ( b != other.b ) {
            return b < other.b;
        }
        return c < other.c;
    }
};


Grid::Grid(int i)
{
    delaunayLocalizer      = NULL;
    voronoiLocalizer       = NULL;
    reinforcementLocalizer = NULL;

    liveDir.resize(3);
    liveDir.at(1) = 0.0;
    liveDir.at(2) = 0.0;
    liveDir.at(3) = -1.0;
}

Grid::~Grid()
{
    for (auto v : delaunayLineList) {
        delete v;
    }

    for (auto v : voronoiLineList) {
        delete v;
    }

    for (auto v : latticeBeamList) {
        delete v;
    }

    for (auto v : latticeLinkList) {
        delete v;
    }

    for (auto v : delaunayVertexList) {
        delete v;
    }

    for (auto v : voronoiVertexList) {
        delete v;
    }

    for (auto v : reinforcementNodeList) {
        delete v;
    }

    for (auto v : vertexList) {
        delete v;
    }

    for (auto v : curveList) {
        delete v;
    }

    for (auto v : surfaceList) {
        delete v;
    }
    for (auto v : regionList) {
        delete v;
    }

    for (auto v : inclusionList) {
        delete v;
    }

    for (auto v : fibreList) {
        delete v;
    }

    for (auto v : interNodeList) {
        delete v;
    }

    //Localizers
    delete delaunayLocalizer;
    delete voronoiLocalizer;
    delete reinforcementLocalizer;
}



void Grid::resolveGridType(const std::string &name)
{
    //Find the right grid type
    if ( !strncasecmp(name.c_str(), "3dsm", 4) ) {
        gridType = _3dSM;
    } else if ( !strncasecmp(name.c_str(), "3dtm", 4) ) {
        gridType = _3dTM;
    } else if ( !strncasecmp(name.c_str(), "2dsmtm", 6) ) {
        gridType = _2dSMTM;
    } else if ( !strncasecmp(name.c_str(), "2dsm", 4) ) {
        gridType = _2dSM;
    } else if ( !strncasecmp(name.c_str(), "2dtm", 4) ) {
        gridType = _2dTM;
    } else {
        converter::errorf("Unknown grid type %s\n", name.c_str() );
    }
    return;
}



bool Grid::readT3d(const std::string &fn,
                   std::vector < Node > & nodes,
                   std::vector < Tri > & tris,
                   std::vector < Tet > & tets)
{
    std::ifstream in(fn);
    if ( !in ) {
        return false;
    }

    int meshType, deg, renum, outType;
    in >> meshType >> deg >> renum >> outType;

    this->t3dOutType = outType;

    int nNodes = 0, nEdges = 0, nTris = 0, nQuads = 0, nTets = 0, nPyr = 0, nWed = 0, nHex = 0;

    if ( meshType == 7 ) {
        in >> nNodes >> nEdges >> nTris >> nQuads >> nTets >> nPyr >> nWed >> nHex;
    } else if ( meshType == 3 ) {
        int nTetras;
        in >> nNodes >> nEdges >> nTris >> nTetras;
        nTets = nTetras;
    } else if ( meshType == 4 ) {
        int nHexas;
        in >> nNodes >> nEdges >> nQuads >> nHexas;
        nHex = nHexas;
    } else {
        return false;
    }

    entityNodes.clear();
    entityTris.clear();

    nodes.clear();
    nodes.reserve(nNodes);

    for (int i = 0; i < nNodes; i++) {
        Node n;
        int entProp;
        in >> n.id >> n.x >> n.y >> n.z >> n.entType >> n.entID >> entProp;
        nodes.push_back(n);
        entityNodes [ n.entType ] [ n.entID ].push_back(n.id);
    }

    // ---------- 1D line segments ----------
    // Emitted by T3D for curves declared with `output yes`. Stored in
    // `lin1ds` and consumed by the rebar emitter; ignored otherwise.
    lin1ds.clear();
    lin1ds.reserve(nEdges);
    for (int i = 0; i < nEdges; i++) {
        Lin1d e;
        int entProp;
        in >> e.id >> e.n1 >> e.n2 >> e.entType >> e.entID >> entProp;
        // Neighbour element ids (bit 32) — skip if present.
        if ( t3dOutType & 32 ) {
            int ng1, ng2;
            in >> ng1 >> ng2;
        }
        lin1ds.push_back(e);
    }

    // ---------- triangles ----------
    tris.clear();
    tris.reserve(nTris);

    for (int i = 0; i < nTris; i++) {
        Tri t {};
        in >> t.id >> t.n1 >> t.n2 >> t.n3 >> t.entType >> t.entID >> t.entProp;

        // optional triangle fields (order matters)

        // iso type (bit 64)
        if ( t3dOutType & 64 ) {
            int iso;
            in >> iso;
        }

        // neighbour element IDs (bit 32)
        if ( t3dOutType & 32 ) {
            int ng1, ng2, ng3;
            in >> ng1 >> ng2 >> ng3;
        }

        // boundary curve IDs + props (bit 8)
        if ( t3dOutType & 8 ) {
            in >> t.bndCurveId [ 0 ] >> t.bndCurveId [ 1 ] >> t.bndCurveId [ 2 ]
            >> t.bndCurveProp [ 0 ] >> t.bndCurveProp [ 1 ] >> t.bndCurveProp [ 2 ];
        }

        tris.push_back(t);
    }

    entityTris.clear();
    for (size_t i = 0; i < tris.size(); ++i) {
        entityTris [ tris [ i ].entType ] [ tris [ i ].entID ].push_back( ( int ) i);
    }

    int cnt = 0;
    for (const auto &t : tris) {
        if ( t.bndCurveId [ 0 ] || t.bndCurveId [ 1 ] || t.bndCurveId [ 2 ] ) {
            cnt++;
        }
    }
    printf("Triangles touching curves: %d / %d\n", cnt, nTris);


    // ---------- tetrahedra ----------
    tets.clear();
    tets.reserve(nTets);

    // consume remainder of current line before using getline
    std::string line;
    std::getline(in, line);

    for (int i = 0; i < nTets; ) {
        if ( !std::getline(in, line) ) {
            converter::error("Unexpected end of file while reading tetrahedra");
        }

        // skip empty lines
        if ( line.find_first_not_of(" \t\r\n") == std::string::npos ) {
            continue;
        }

        std::istringstream iss(line);

        Tet t {};

        if ( !( iss >> t.id >> t.n1 >> t.n2 >> t.n3 >> t.n4
                >> t.entType >> t.entID >> t.entProp ) ) {
            converter::error("Failed to parse tetrahedron line");
        }

        // For outType 8, tetra lines appear to contain:
        // 4 face entity IDs, 4 face entity types, 4 face props
        for (int k = 0; k < 4; ++k) {
            if ( !( iss >> t.faceEntID [ k ] ) ) {
                t.faceEntID [ k ] = 0;
            }
        }

        for (int k = 0; k < 4; ++k) {
            if ( !( iss >> t.faceEntType [ k ] ) ) {
                t.faceEntType [ k ] = 0;
            }
        }

        for (int k = 0; k < 4; ++k) {
            if ( !( iss >> t.faceEntProp [ k ] ) ) {
                t.faceEntProp [ k ] = 0;
            }
        }

        tets.push_back(t);
        ++i;
    }

    return true;
}


int Grid::entityTypeFromString(const std::string &s) const {
    if ( s == "vertex" ) {
        return 1;
    }
    if ( s == "curve" ) {
        return 2;
    }
    if ( s == "surface" ) {
        return 3;
    }
    if ( s == "patch" ) {
        return 5;
    }
    if ( s == "shell" ) {
        return 6;
    }
    return -1;
}


/*This function reconstructs the boundary triangle mesh from the tetrahedra and transfers the T3D face classification, so that the original T3D patch/surface numbering can be used for loads, BCs, sets, and other input control.*/
void Grid::buildBoundaryTrisFromTets()
{
    struct FaceInfo {
        int tetIndex;
        int localFace;
    };

    std::map < FaceKey, std::vector < FaceInfo >> faceMap;

    for (size_t ti = 0; ti < tets.size(); ++ti) {
        const Tet &t = tets [ ti ];

        int fn[ 4 ] [ 3 ] = {
            {
                t.n1, t.n2, t.n3
            },                // T3D face 1
            {
                t.n1, t.n2, t.n4
            },                // T3D face 2
            {
                t.n2, t.n3, t.n4
            },                // T3D face 3
            {
                t.n1, t.n3, t.n4
            }                 // T3D face 4
        };

        for (int k = 0; k < 4; ++k) {
            FaceKey key(fn [ k ] [ 0 ], fn [ k ] [ 1 ], fn [ k ] [ 2 ]);
            faceMap [ key ].push_back({ ( int ) ti, k });
        }
    }

    tris.clear();
    int triID = 1;

    for (const auto &kv : faceMap) {
        if ( kv.second.size() == 1 ) {
            const FaceInfo &fi = kv.second [ 0 ];
            const Tet &t = tets [ fi.tetIndex ];
            int lf = fi.localFace;

            Tri tr {};
            tr.id = triID++;
            tr.n1 = kv.first.a;
            tr.n2 = kv.first.b;
            tr.n3 = kv.first.c;

            tr.entType = t.faceEntType [ lf ];
            tr.entID   = t.faceEntID [ lf ];
            tr.entProp = t.faceEntProp [ lf ];

            tr.bndCurveId [ 0 ] = tr.bndCurveId [ 1 ] = tr.bndCurveId [ 2 ] = 0;
            tr.bndCurveProp [ 0 ] = tr.bndCurveProp [ 1 ] = tr.bndCurveProp [ 2 ] = 0;

            tris.push_back(tr);
        }
    }
}

void Grid::buildCurveSegsFromTris()
{
    curveSegs.clear();
    curveToSegIdx.clear();

    std::unordered_set < long long > seen;
    seen.reserve(tris.size() * 2);

    auto makeKey = [] ( int cid, int a, int b )->long long {
        if ( a > b ) {
            std::swap(a, b);
        }
        return ( ( long long ) cid << 42 ) ^ ( ( long long ) a << 21 ) ^ ( long long ) b;
    };

    for (const Tri &t : tris) {
        const int n[ 3 ] = {
            t.n1, t.n2, t.n3
        };
        const int ea[ 3 ] [ 2 ] = { {
                                        0, 1
                                    }, {
                                        1, 2
                                    }, {
                                        2, 0
                                    } };              // (n1-n2),(n2-n3),(n3-n1)

        for (int e = 0; e < 3; ++e) {
            const int cid = t.bndCurveId [ e ];
            if ( cid <= 0 ) {
                continue;
            }

            int a = n [ ea [ e ] [ 0 ] ];
            int b = n [ ea [ e ] [ 1 ] ];
            if ( a > b ) {
                std::swap(a, b);
            }

            long long key = makeKey(cid, a, b);
            if ( seen.find(key) != seen.end() ) {
                continue;
            }
            seen.insert(key);

            int idx = ( int ) curveSegs.size();
            curveSegs.push_back({ a, b, cid });
            curveToSegIdx [ cid ].push_back(idx);
        }
    }
}


void Grid::buildEdgeAdjacency3D()
{
    edgeToTets.assign(edges.size(), {});
    edgeToBoundaryTris.assign(edges.size(), {});

    std::map < std::pair < int, int >, int > edgeMap;
    for (size_t ei = 0; ei < edges.size(); ++ei) {
        int a = edges [ ei ].n1;
        int b = edges [ ei ].n2;
        if ( a > b ) {
            std::swap(a, b);
        }
        edgeMap [ { a, b } ] = ( int ) ei;
    }

    // tetra adjacency
    for (size_t ti = 0; ti < tets.size(); ++ti) {
        const Tet &t = tets [ ti ];

        int en[ 6 ] [ 2 ] = {
            {
                t.n1, t.n2
            }, {
                t.n1, t.n3
            }, {
                t.n1, t.n4
            },
            {
                t.n2, t.n3
            }, {
                t.n2, t.n4
            }, {
                t.n3, t.n4
            }
        };

        for (int k = 0; k < 6; ++k) {
            int a = en [ k ] [ 0 ];
            int b = en [ k ] [ 1 ];
            if ( a > b ) {
                std::swap(a, b);
            }

            auto it = edgeMap.find({ a, b });
            if ( it != edgeMap.end() ) {
                edgeToTets [ it->second ].push_back( ( int ) ti);
            }
        }
    }

    // boundary triangle adjacency
    for (size_t trii = 0; trii < tris.size(); ++trii) {
        const Tri &tr = tris [ trii ];

        int en[ 3 ] [ 2 ] = {
            {
                tr.n1, tr.n2
            },
            {
                tr.n2, tr.n3
            },
            {
                tr.n3, tr.n1
            }
        };

        for (int k = 0; k < 3; ++k) {
            int a = en [ k ] [ 0 ];
            int b = en [ k ] [ 1 ];
            if ( a > b ) {
                std::swap(a, b);
            }

            auto it = edgeMap.find({ a, b });
            if ( it != edgeMap.end() ) {
                edgeToBoundaryTris [ it->second ].push_back( ( int ) trii);
            }
        }
    }
}


oofem::FloatArray Grid::tetBarycentre(int tetIndex) const
{
    const Tet &t = tets [ tetIndex ];

    oofem::FloatArray x1 = getX(t.n1);
    oofem::FloatArray x2 = getX(t.n2);
    oofem::FloatArray x3 = getX(t.n3);
    oofem::FloatArray x4 = getX(t.n4);

    oofem::FloatArray c(3);
    c.zero();
    c.add(x1);
    c.add(x2);
    c.add(x3);
    c.add(x4);
    c.times(0.25);

    return c;
}


oofem::FloatArray Grid::faceBarycentre(int triIndex) const
{
    const Tri &t = tris [ triIndex ];

    oofem::FloatArray x1 = getX(t.n1);
    oofem::FloatArray x2 = getX(t.n2);
    oofem::FloatArray x3 = getX(t.n3);

    oofem::FloatArray c(3);
    c.zero();
    c.add(x1);
    c.add(x2);
    c.add(x3);
    c.times(1.0 / 3.0);

    return c;
}

void Grid::buildEdgePolygon3D(int edgeIndex, oofem::FloatArray &polycoords) const
{
    const Edge &e = edges [ edgeIndex ];

    oofem::FloatArray xi = getX(e.n1);
    oofem::FloatArray xj = getX(e.n2);

    // midpoint
    oofem::FloatArray xm(3);
    xm = xi;
    xm.add(xj);
    xm.times(0.5);

    // edge direction
    oofem::FloatArray u(3);
    u.beDifferenceOf(xj, xi);
    double L = u.computeNorm();
    if ( L <= 0.0 ) {
        converter::error("Zero length edge in buildEdgePolygon3D");
    }
    u.times(1.0 / L);

    // transverse basis r,s
    oofem::FloatArray ref(3), r(3), s(3);
    ref.zero();
    ref.at(3) = 1.0;

    if ( fabs(u.dotProduct(ref) ) > 0.9 ) {
        ref.zero();
        ref.at(2) = 1.0;
    }

    r.beVectorProductOf(ref, u);
    r.normalize();

    s.beVectorProductOf(u, r);
    s.normalize();

    struct PolarPoint {
        double ang;
        oofem::FloatArray p;
    };

    std::vector < PolarPoint > pts;

    auto addProjectedPoint = [ & ](const oofem::FloatArray & c)
    {
        oofem::FloatArray d(3), tmp(3), proj(3);
        d.beDifferenceOf(c, xm);

        tmp = u;
        tmp.times(d.dotProduct(u) );

        proj = d;
        proj.subtract(tmp);

        double pr = proj.dotProduct(r);
        double ps = proj.dotProduct(s);
        double ang = atan2(ps, pr);

        oofem::FloatArray xp(3);
        xp = xm;
        xp.add(proj);

        pts.push_back({ ang, xp });
    };

    const size_t ntets  = edgeToTets [ edgeIndex ].size();

    // --- special case: one tetra only ---
    if ( ntets == 1 ) {
        addProjectedPoint(tetBarycentre(edgeToTets [ edgeIndex ] [ 0 ]) );

        for (int triIdx : edgeToBoundaryTris [ edgeIndex ]) {
            addProjectedPoint(faceBarycentre(triIdx) );
        }

        // add midpoint itself as 4th stabilising point
        addProjectedPoint(xm);
    } else {
        // standard case
        for (int tetIdx : edgeToTets [ edgeIndex ]) {
            addProjectedPoint(tetBarycentre(tetIdx) );
        }

        for (int triIdx : edgeToBoundaryTris [ edgeIndex ]) {
            addProjectedPoint(faceBarycentre(triIdx) );
        }
    }

    if ( pts.size() < 3 ) {
        converter::error("Not enough points to build 3D edge polygon");
    }

    std::sort(pts.begin(), pts.end(),
              [] ( const PolarPoint &a, const PolarPoint &b ) {
        return a.ang < b.ang;
    });

    // remove duplicates
    const double tol = 1e-10;
    std::vector < oofem::FloatArray > uniquePts;

    for (const auto &pp : pts) {
        bool isNew = true;
        for (const auto &up : uniquePts) {
            oofem::FloatArray d(3);
            d.beDifferenceOf(pp.p, up);
            if ( d.computeNorm() < tol ) {
                isNew = false;
                break;
            }
        }
        if ( isNew ) {
            uniquePts.push_back(pp.p);
        }
    }

    if ( uniquePts.size() < 3 ) {
        converter::error("Polygon degenerates after duplicate removal");
    }

    polycoords.resize(3 * ( int ) uniquePts.size() );
    for (size_t k = 0; k < uniquePts.size(); ++k) {
        polycoords.at(3 * ( int ) k + 1) = uniquePts [ k ].at(1);
        polycoords.at(3 * ( int ) k + 2) = uniquePts [ k ].at(2);
        polycoords.at(3 * ( int ) k + 3) = uniquePts [ k ].at(3);
    }
}

void Grid::write3DEdgeSection(std::ostream &out, int &eid, const Edge &e, int edgeIndex)
{
    const EdgeSpec spec = resolveEdgeSpec(e, EdgeSpec{ "lattice3D", 1, 1 });

    oofem::FloatArray polycoords;
    buildEdgePolygon3D(edgeIndex, polycoords);

    out << spec.elementName << " " << eid++
        << " nodes 2 " << e.n1 << " " << e.n2
        << " crossSect " << spec.crossSect
        << " mat " << spec.material
        << " polycoords " << polycoords.giveSize() << " "
        << std::scientific;

    for (int k = 1; k <= polycoords.giveSize(); ++k) {
        out << polycoords.at(k);
        if ( k < polycoords.giveSize() ) {
            out << " ";
        }
    }
    out << "\n";
}


void Grid::readControlRecords()
{
    std::ifstream in(controlFileName);
    if ( !in ) {
        converter::errorf("Cannot open control file '%s'", controlFileName.c_str());
    }

    std::string line;

    while ( std::getline(in, line) ) {
        std::istringstream iss(line);

        std::string tag;
        if ( !( iss >> tag ) ) {
            continue;
        }

        // -----------------------
        // #@BC  (T3D pipeline)
        // -----------------------
        if ( tag == "#@BC" ) {
            BCRequest bc;

            std::string typeStr;
            iss >> typeStr >> bc.entID;

            bc.entType = entityTypeFromString(typeStr);
            if ( bc.entType < 0 ) {
                converter::error("Unknown BC entity type");
            }

            std::string token;
            while ( iss >> token ) {
                if ( token == "vertices" ) {
                    // read integers until next token is not an int
                    while ( true ) {
                        int v;
                        std::streampos p = iss.tellg();
                        if ( iss >> v ) {
                            bc.extraVertices.push_back(v);
                        } else {
                            iss.clear();
                            iss.seekg(p);
                            break;
                        }
                    }
                } else if ( token == "dofs" ) {
                    int n;
                    iss >> n;
                    bc.dofs.resize(n);
                    for (int i = 0; i < n; ++i) {
                        iss >> bc.dofs [ i ];
                    }
                } else if ( token == "values" ) {
                    int n;
                    iss >> n;
                    bc.values.resize(n);
                    for (int i = 0; i < n; ++i) {
                        iss >> bc.values [ i ];
                    }
                } else if ( token == "ltf" ) {
                    iss >> bc.ltf;
                }
            }

            if ( bc.dofs.empty() || bc.values.empty() || bc.dofs.size() != bc.values.size() ) {
                converter::error("Invalid #@BC: dofs/values missing or size mismatch");
            }

            bcRequests.push_back(std::move(bc) );
        }
        // -----------------------
        // #@LOAD  (T3D pipeline)
        // -----------------------
        else if ( tag == "#@LOAD" ) {
            LoadRequest lr;

            std::string typeStr;
            iss >> typeStr >> lr.entID;            // e.g. "patch 1"
            lr.entType = entityTypeFromString(typeStr);
            if ( lr.entType < 0 ) {
                converter::error("Unknown LOAD entity type");
            }

            std::string qLabel;
            iss >> qLabel >> lr.q;                 // expects "q 3000"
            if ( qLabel != "q" ) {
                converter::error("Invalid #@LOAD: expected 'q <value>'");
            }

            // Optional trailing keywords: currently only `ltf <id>`.
            std::string token;
            while ( iss >> token ) {
                if ( token == "ltf" ) {
                    iss >> lr.ltf;
                } else {
                    converter::errorf("Unknown #@LOAD keyword '%s'", token.c_str() );
                }
            }

            loadRequests.push_back(std::move(lr) );
        }
        // ---- load direction ----  (T3D pipeline)
        else if ( tag == "#@DIR" ) {
            liveDir.resize(3);
            iss >> liveDir.at(1) >> liveDir.at(2) >> liveDir.at(3);
            liveDir.normalize();
        }
        // -----------------------
        // #@THICKNESS  (T3D pipeline)
        // -----------------------
        else if ( tag == "#@THICKNESS" ) {
            std::string next;
            if ( !( iss >> next ) ) {
                converter::error("Invalid #@THICKNESS line");
            }

            if ( std::isdigit(next [ 0 ]) || next [ 0 ] == '.' || next [ 0 ] == '-' ) {
                // Case 1: global thickness
                defaultThickness = std::stod(next);
            } else {
                // Case 2: entity-specific
                int entType = entityTypeFromString(next);
                if ( entType < 0 ) {
                    converter::error("Unknown entity type in #@THICKNESS");
                }
                int entID;
                double t;
                iss >> entID >> t;
                entityThickness [ entType ] [ entID ] = t;
            }
        } else if ( tag == "#@element" ) {
            // (T3D)    #@element <entityKind> <entityID> <elementName> <crossSect> <mat>
            // (3DSM)   #@element material <mat> <elementName>
            std::string kind;
            iss >> kind;
            if ( kind == "material" ) {
                // Delaunay/qhull path: override the element name for every inside
                // line that resolves to material <mat> (see give3DSMOutput). The
                // 3DSM writer already emits crossSect == mat == <mat> with the
                // Voronoi facet as polycoords, which is exactly the record a
                // latticecontact3d interface element expects.
                int matId = 0;
                std::string elementName;
                if ( !( iss >> matId >> elementName ) ) {
                    converter::error("Malformed #@element material — expected: material <mat> <name>");
                }
                elementNameByMaterial[ matId ] = elementName;
            } else {
                int entType = entityTypeFromString(kind);
                if ( entType < 0 ) {
                    converter::errorf("Unknown entity kind '%s' in #@element directive", kind.c_str());
                }
                int entID = 0;
                std::string elementName;
                int crossSect = 1, material = 1;
                if ( !( iss >> entID >> elementName >> crossSect >> material ) ) {
                    converter::error("Malformed #@element directive — expected: <kind> <id> <name> <cs> <mat>");
                }
                elementSpecsByEntity[ { entType, entID } ] = EdgeSpec{ elementName, crossSect, material };
            }
        } else if ( tag == "#@rebar" ) {
            // (T3D) #@rebar <curveID> diameter <d> crossSect <cs> mat <m>
            //               bondCS <bcs> bondMat <bmat> [element <name>]
            //
            // Flags a T3D curve (meshed independently with `output yes`) as a
            // reinforcement bar. Emits one rebar element per curve segment
            // (default `lattice3Dnl`; override via the optional `element`
            // keyword) and one latticelink3D per rebar node back to the
            // nearest matrix Delaunay vertex; see writeT3dRebarOofem.
            RebarSpec r;
            if ( !( iss >> r.curveID ) ) {
                converter::error("Malformed #@rebar — expected '<curveID> "
                                 "diameter <d> crossSect <cs> mat <m> "
                                 "bondCS <bcs> bondMat <bmat>'");
            }
            std::string kw;
            while ( iss >> kw ) {
                if ( kw == "diameter" ) {
                    iss >> r.diameter;
                } else if ( kw == "crossSect" ) {
                    iss >> r.crossSect;
                } else if ( kw == "mat" ) {
                    iss >> r.material;
                } else if ( kw == "bondCS" ) {
                    iss >> r.bondCS;
                } else if ( kw == "bondMat" ) {
                    iss >> r.bondMat;
                } else if ( kw == "element" ) {
                    iss >> r.element;
                } else {
                    converter::errorf("Unknown #@rebar keyword '%s'", kw.c_str() );
                }
            }
            if ( r.curveID <= 0 || r.diameter <= 0. ) {
                converter::error("#@rebar requires curveID > 0 and diameter > 0");
            }
            rebarSpecs.push_back(r);
        } else if ( tag == "#@3DSECTION" ) {
            // (T3D)
            std::string mode;
            iss >> mode;
            use3DFrameSection = ( mode == "FRAME" );
        } else if ( tag == "#@SHELLWIDTHSCALE" ) {
            // (T3D)
            iss >> shellWidthScale;
        }
        // -----------------------
        // Qhull pipeline directives follow.
        // -----------------------
        else if ( tag == "#@grid" ) {
            std::string typeName;
            iss >> typeName;
            for (char &c : typeName) {
                c = std::tolower(static_cast< unsigned char >(c));
            }
            resolveGridType(typeName);
        } else if ( tag == "#@diam" ) {
            iss >> diameter;
            TOL = 1.e-6 * diameter;
        } else if ( tag == "#@perflag" ) {
            int n;
            iss >> n;
            periodicityFlag.resize(n);
            for (int i = 1; i <= n; ++i) {
                iss >> periodicityFlag.at(i);
            }
        } else if ( tag == "#@ranint" ) {
            iss >> randomInteger;
            if ( randomInteger >= 0 ) {
                randomInteger = -time(NULL);
            }
        } else if ( tag == "#@pov" ) {
            // Opt in to writing the POV-Ray rendering files alongside oofem.in.
            emitPovOutput = true;
        } else if ( tag == "#@vtk" ) {
            // Opt in to writing the ParaView .vtu files alongside oofem.in.
            emitVtkOutput = true;
        } else if ( tag == "#@prism" ) {
            int num;
            iss >> num;

            std::string boxKw;
            int boxSize;
            iss >> boxKw >> boxSize;

            oofem::FloatArray box(boxSize);
            for (int i = 1; i <= boxSize; ++i) {
                iss >> box.at(i);
            }

            auto *p = new Prism(num, this);
            p->setBox(box);
            regionList.resize(std::max(( int ) regionList.size(), num), nullptr);
            setRegion(num, p);
        } else if ( tag == "#@rect" ) {
            int num;
            iss >> num;
            std::string boxKw;
            int boxSize;
            iss >> boxKw >> boxSize;
            if ( boxKw != "box" || boxSize != 4 ) {
                converter::error("Malformed #@rect — expected 'box 4 xmin ymin xmax ymax'");
            }
            oofem::FloatArray box(4);
            for (int i = 1; i <= 4; ++i) {
                iss >> box.at(i);
            }
            auto *r = new Rect(num, this);
            r->setBox(box);
            regionList.resize(std::max(( int ) regionList.size(), num), nullptr);
            setRegion(num, r);
        } else if ( tag == "#@thickness" ) {
            iss >> latticeThickness;
        } else if ( tag == "#@cylinder" ) {
            int num;
            iss >> num;

            std::string lineKw;
            int lineSize;
            iss >> lineKw >> lineSize;

            oofem::FloatArray lin(lineSize);
            for (int i = 1; i <= lineSize; ++i) {
                iss >> lin.at(i);
            }

            double rad = 0.0;
            std::string radKw;
            iss >> radKw >> rad;

            auto *c = new Cylinder(num, this);
            c->setLine(lin);
            c->setRadius(rad);
            regionList.resize(std::max(( int ) regionList.size(), num), nullptr);
            setRegion(num, c);
        } else if ( tag == "#@interfacecylinder" ) {
            int num;
            iss >> num;

            std::string lineKw;
            int lineSize;
            iss >> lineKw >> lineSize;

            oofem::FloatArray lin(lineSize);
            for (int i = 1; i <= lineSize; ++i) {
                iss >> lin.at(i);
            }

            double rad = 0.0;
            std::string radKw;
            iss >> radKw >> rad;

            double itz = diameter;
            std::string token;
            while ( iss >> token ) {
                if ( token == "itz" ) {
                    iss >> itz;
                }
            }

            auto *ic = new InterfaceCylinder(num, this);
            ic->setLine(lin);
            ic->setRadius(rad);
            ic->setITZThickness(itz);
            inclusionList.resize(std::max(( int ) inclusionList.size(), num), nullptr);
            setInclusion(num, ic);
        } else if ( tag == "#@fibre" ) {
            int num;
            iss >> num;

            std::string kw;
            int sz = 0;
            iss >> kw >> sz;
            oofem::FloatArray endpoints(sz);
            for ( int i = 1; i <= sz; ++i ) {
                iss >> endpoints.at(i);
            }

            iss >> kw;            // "diameter"
            double diam = 0.0;
            iss >> diam;

            auto *f = new Fibre(num, this);
            f->initializeFromCoords(endpoints, diam);
            fibreList.resize(std::max(( int ) fibreList.size(), num), nullptr);
            setFibre(num, f);
        } else if ( tag == "#@controlvertex" ) {
            // #@controlvertex <id> coords {2|3} x y [z]
            int id;
            iss >> id;
            std::string kw;
            int sz = 0;
            iss >> kw >> sz;
            if ( kw != "coords" || ( sz != 2 && sz != 3 ) ) {
                converter::error("Malformed #@controlvertex — expected 'coords 2 x y' (2D) or 'coords 3 x y z' (3D)");
            }
            oofem::FloatArray c(3);
            c.zero();
            if ( sz == 3 ) {
                iss >> c.at(1) >> c.at(2) >> c.at(3);
            } else {
                iss >> c.at(1) >> c.at(2);
            }
            controlVertexDefinitions.emplace_back(id, c);
        } else if ( tag == "#@notch" ) {
            // #@notch <id> box {4|6} <coords> (material <m> | delete)
            //   box 4 xmin ymin xmax ymax              (2D form, z slot = 0)
            //   box 6 xmin ymin zmin xmax ymax zmax    (3D form)
            int num;
            iss >> num;
            std::string kw;
            int sz = 0;
            iss >> kw >> sz;
            if ( kw != "box" || ( sz != 4 && sz != 6 ) ) {
                converter::error("Malformed #@notch — expected 'box 4 xmin ymin xmax ymax' (2D) or 'box 6 xmin ymin zmin xmax ymax zmax' (3D), then (material <m> | delete)");
            }
            NotchSpec n;
            if ( sz == 6 ) {
                iss >> n.xmin >> n.ymin >> n.zmin >> n.xmax >> n.ymax >> n.zmax;
            } else {
                iss >> n.xmin >> n.ymin >> n.xmax >> n.ymax;
                n.zmin = 0.;
                n.zmax = 0.;
            }
            iss >> kw;
            if ( kw == "delete" ) {
                n.deleteFlag = true;
            } else if ( kw == "material" ) {
                iss >> n.material;
            } else {
                converter::errorf("Malformed #@notch — expected 'material <m>' or 'delete', got '%s'",
                                  kw.c_str() );
            }
            notchSpecs.push_back(n);
        } else if ( tag == "#@sphereinclusion" ) {
            // #@sphereinclusion <id> centre 3 x y z radius r itz t
            //   inside <mi> interface <mif>
            int num;
            iss >> num;
            std::string kw;
            int sz = 0;
            iss >> kw >> sz;              // "centre" 3
            if ( kw != "centre" || sz != 3 ) {
                converter::error("Malformed #@sphereinclusion — expected 'centre 3 x y z'");
            }
            SphereInclusionSpec s;
            iss >> s.cx >> s.cy >> s.cz;
            iss >> kw >> s.radius;        // "radius" r
            if ( kw != "radius" ) {
                converter::error("Malformed #@sphereinclusion — expected 'radius <r>'");
            }
            iss >> kw >> s.itz;           // "itz" t
            if ( kw != "itz" ) {
                converter::error("Malformed #@sphereinclusion — expected 'itz <t>'");
            }
            iss >> kw >> s.inside;        // "inside" mi
            if ( kw != "inside" ) {
                converter::error("Malformed #@sphereinclusion — expected 'inside <m>'");
            }
            iss >> kw >> s.interface_;    // "interface" mif
            if ( kw != "interface" ) {
                converter::error("Malformed #@sphereinclusion — expected 'interface <m>'");
            }
            sphereInclusionSpecs.push_back(s);
        } else if ( tag == "#@disk" ) {
            // #@disk <id> centre 2 cx cy radius r
            // Circular domain region (2D analog of #@cylinder). The domain is the
            // inside of this circle; the Disk region both classifies points and
            // projects boundary Voronoi cross-section nodes radially onto the
            // circle. Holes are separate #@holedisk inclusions. Matches the
            // generator's #@disk seeding.
            int num;
            iss >> num;
            std::string kw;
            int sz = 0;
            iss >> kw >> sz;              // "centre" 2
            if ( kw != "centre" || sz != 2 ) {
                converter::error("Malformed #@disk — expected 'centre 2 cx cy'");
            }
            oofem::FloatArray centre(2);
            iss >> centre.at(1) >> centre.at(2);
            double rad = 0.;
            iss >> kw >> rad;            // "radius" r
            if ( kw != "radius" ) {
                converter::error("Malformed #@disk — expected 'radius <r>'");
            }
            auto *d = new Disk(num, this);
            d->setCentre(centre);
            d->setRadius(rad);
            regionList.resize(std::max(( int ) regionList.size(), num), nullptr);
            setRegion(num, d);
        } else if ( tag == "#@diskinclusion" ) {
            // #@diskinclusion <id> centre 2 cx cy radius r itz t
            //   inside <mi> interface <mif>
            // 2D analog of #@sphereinclusion. Internally stored as a
            // SphereInclusionSpec with `cz = 0` — the existing 3D
            // midpoint test then evaluates correctly in 2D where every
            // vertex has z = 0.
            int num;
            iss >> num;
            std::string kw;
            int sz = 0;
            iss >> kw >> sz;              // "centre" 2
            if ( kw != "centre" || sz != 2 ) {
                converter::error("Malformed #@diskinclusion — expected 'centre 2 cx cy'");
            }
            double cx, cy, radius;
            iss >> cx >> cy;
            iss >> kw >> radius;          // "radius" r
            if ( kw != "radius" ) {
                converter::error("Malformed #@diskinclusion — expected 'radius <r>'");
            }
            iss >> kw;
            if ( kw == "delete" ) {       // hole/void: a first-class HoleDisk
                holeList.push_back(new HoleDisk(num, cx, cy, radius) );
            } else if ( kw == "itz" ) {
                SphereInclusionSpec s;
                s.number = num;
                s.cx = cx; s.cy = cy; s.cz = 0.; s.radius = radius;
                iss >> s.itz;             // "itz" t
                iss >> kw >> s.inside;    // "inside" mi
                if ( kw != "inside" ) {
                    converter::error("Malformed #@diskinclusion — expected 'inside <m>'");
                }
                iss >> kw >> s.interface_;    // "interface" mif
                if ( kw != "interface" ) {
                    converter::error("Malformed #@diskinclusion — expected 'interface <m>'");
                }
                sphereInclusionSpecs.push_back(s);
            } else {
                converter::error("Malformed #@diskinclusion — expected 'itz <t> inside <m> interface <m>' or 'delete'");
            }
        } else if ( tag == "#@holedisk" ) {
            // #@holedisk <id> centre 2 cx cy radius r
            // A circular hole/void — the converter counterpart of the generator's
            // #@holedisk (same line works in both files). Equivalent to
            // #@diskinclusion <id> centre 2 cx cy radius r delete.
            int num;
            iss >> num;
            std::string kw;
            int sz = 0;
            iss >> kw >> sz;              // "centre" 2
            if ( kw != "centre" || sz != 2 ) {
                converter::error("Malformed #@holedisk — expected 'centre 2 cx cy'");
            }
            double cx, cy, radius;
            iss >> cx >> cy;
            iss >> kw >> radius;          // "radius" r
            if ( kw != "radius" ) {
                converter::error("Malformed #@holedisk — expected 'radius <r>'");
            }
            holeList.push_back(new HoleDisk(num, cx, cy, radius) );
        } else if ( tag == "#@cylinderinclusion" ) {
            // #@cylinderinclusion <id> line 6 x1 y1 z1 x2 y2 z2
            //   radius r itz t inside <mi> interface <mif>
            int num;
            iss >> num;
            std::string kw;
            int sz = 0;
            iss >> kw >> sz;              // "line" 6
            if ( kw != "line" || sz != 6 ) {
                converter::error("Malformed #@cylinderinclusion — expected 'line 6 x1 y1 z1 x2 y2 z2'");
            }
            CylinderInclusionSpec c;
            iss >> c.x1 >> c.y1 >> c.z1 >> c.x2 >> c.y2 >> c.z2;
            iss >> kw >> c.radius;        // "radius" r
            if ( kw != "radius" ) {
                converter::error("Malformed #@cylinderinclusion — expected 'radius <r>'");
            }
            iss >> kw >> c.itz;           // "itz" t
            if ( kw != "itz" ) {
                converter::error("Malformed #@cylinderinclusion — expected 'itz <t>'");
            }
            iss >> kw >> c.inside;
            if ( kw != "inside" ) {
                converter::error("Malformed #@cylinderinclusion — expected 'inside <m>'");
            }
            iss >> kw >> c.interface_;
            if ( kw != "interface" ) {
                converter::error("Malformed #@cylinderinclusion — expected 'interface <m>'");
            }
            // Optional: debond <s0> <s1> <matDebond> — interface elements whose
            // midpoint axial position s (arclength from point 1) lies in
            // [s0, s1] get material <matDebond> instead of <interface_>.
            std::string opt;
            if ( iss >> opt ) {
                if ( opt != "debond" ) {
                    converter::errorf("Unknown #@cylinderinclusion keyword '%s' — expected 'debond <s0> <s1> <mat>'", opt.c_str());
                }
                if ( !( iss >> c.debondStart >> c.debondEnd >> c.debondInterface ) ) {
                    converter::error("Malformed #@cylinderinclusion debond — expected 'debond <s0> <s1> <mat>'");
                }
                c.hasDebond = true;
            }
            cylinderInclusionSpecs.push_back(c);
        } else if ( tag == "#@bodyload" ) {
            // #@bodyload <mat> <bc_id> — any element whose crossSect/mat
            // resolves to <mat> gets "bodyloads 1 <bc_id>" appended. Decouples
            // bodyload placement from inclusion directives: Wong uses
            // `#@bodyload 1 2` (matrix only, eigenstrain), the corrosion
            // cylinder test uses `#@bodyload 3 3` (interface only,
            // eigendisplacement).
            int mat = 0, bc = 0;
            if ( !( iss >> mat >> bc ) ) {
                converter::error("Malformed #@bodyload — expected '<mat> <bc_id>'");
            }
            bodyloadByMaterial[mat] = bc;
        } else if ( tag == "#@couplingflag" ) {
            // #@couplingflag — toggle. When present, emitters append
            // "couplingflag 1 couplingnumber N <ids>" to each element record.
            // Used by staggered SMTM analyses (e.g. Wong percolation) where
            // the SM and TM subproblems exchange data element-by-element.
            emitCouplingFlag = true;
        } else if ( tag == "#@coupling" ) {
            // #@coupling hole <id> ltf <id> { pressure <p> | neumann tmbc <bc> }
            //   Hydro-mechanical boundary coupling on the rim of #@holedisk <id>
            //   (transport → mechanical). `ltf` scales the rim pressure.
            // #@coupling inclusion <id> dirichlet ltf <id>
            //   Displacement-driven coupling (mechanical → transport): the radial
            //   ITZ structural stress of #@diskinclusion <id> drives the pore
            //   pressure at the dual midline transport nodes, emitted as
            //   per-node LatticeDirichletCoupling boundary conditions.
            std::string kw;
            if ( !( iss >> kw ) ) {
                converter::error("Malformed #@coupling — expected 'hole ...' or 'inclusion ...'");
            }
            if ( kw == "hole" ) {
                iss >> couplingHoleId;
                while ( iss >> kw ) {
                    if ( kw == "ltf" ) {
                        iss >> couplingLtf;
                    } else if ( kw == "pressure" ) {
                        iss >> couplingPressure;
                    } else if ( kw == "neumann" ) {
                        couplingNeumann = true;
                    } else if ( kw == "tmbc" ) {
                        iss >> couplingTmBc;
                    } else {
                        converter::errorf("#@coupling — unknown keyword '%s'", kw.c_str() );
                    }
                }
            } else if ( kw == "inclusion" ) {
                iss >> couplingInclusionId;
                couplingDirichlet = true;
                while ( iss >> kw ) {
                    if ( kw == "dirichlet" ) {
                        // mode flag — Dirichlet coupling is the only inclusion mode
                    } else if ( kw == "ltf" ) {
                        iss >> couplingLtf;
                    } else {
                        converter::errorf("#@coupling — unknown keyword '%s'", kw.c_str() );
                    }
                }
            } else {
                converter::errorf("#@coupling — expected 'hole <id> ...' or 'inclusion <id> dirichlet ...', got '%s'", kw.c_str() );
            }
            couplingEnabled = true;
        } else if ( tag == "#@tmcontrol" ) {
            // #@tmcontrol <path>
            // TM control template for a combined #@grid 2dSMTM run.
            if ( !( iss >> tmControlFileName ) ) {
                converter::error("Malformed #@tmcontrol — expected '<path>'");
            }
        } else if ( tag == "#@rigidarm" ) {
            // #@rigidarm <master_ctl_id> face <axis> <side>
            //   mastermask 6 m1..m6 doftype 6 d1..d6
            // `<axis>` is 1|2|3 (x|y|z); `<side>` is min|max.
            RigidArmSpec ra;
            std::string kw, sideWord;
            int axis = 0;
            if ( !( iss >> ra.masterCtlId >> kw >> axis >> sideWord ) || kw != "face" ) {
                converter::error("Malformed #@rigidarm — expected '<master_ctl_id> face <axis> <side> mastermask 6 … doftype 6 …'");
            }
            if ( axis < 1 || axis > 3 ) {
                converter::error("#@rigidarm — axis must be 1, 2 or 3");
            }
            if ( sideWord != "min" && sideWord != "max" ) {
                converter::error("#@rigidarm — side must be 'min' or 'max'");
            }
            ra.axis = axis;
            ra.sideMax = ( sideWord == "max" );
            iss >> kw;                // "mastermask"
            if ( kw != "mastermask" ) {
                converter::error("#@rigidarm — expected 'mastermask 6 …'");
            }
            int sz = 0;
            iss >> sz;
            if ( sz != 6 ) {
                converter::error("#@rigidarm — mastermask must have size 6");
            }
            ra.mastermask.resize(6);
            for ( int i = 1; i <= 6; ++i ) iss >> ra.mastermask.at(i);
            iss >> kw;                // "doftype"
            if ( kw != "doftype" ) {
                converter::error("#@rigidarm — expected 'doftype 6 …' after mastermask");
            }
            iss >> sz;
            if ( sz != 6 ) {
                converter::error("#@rigidarm — doftype must have size 6");
            }
            ra.doftype.resize(6);
            for ( int i = 1; i <= 6; ++i ) iss >> ra.doftype.at(i);
            rigidArmSpecs.push_back(ra);
        } else if ( tag == "#@slaveside" ) {
            // #@slaveside <master_ctl_id> face <axis> <min|max> dofs <list> [inclusiononly]
            // Slaves the listed DOFs of every Delaunay vertex on the chosen
            // face plane to the named control vertex via DT_simpleSlave. With
            // `inclusiononly` only nodes inside an inclusion (the reinforcement)
            // are slaved.
            SlaveSideSpec ss;
            std::string kw, sideWord;
            int axis = 0;
            if ( !( iss >> ss.masterCtlId >> kw >> axis >> sideWord ) || kw != "face" ) {
                converter::error("Malformed #@slaveside — expected '<master_ctl_id> face <axis> <min|max> dofs <list>'");
            }
            if ( axis < 1 || axis > 3 ) {
                converter::error("#@slaveside — axis must be 1, 2 or 3");
            }
            if ( sideWord != "min" && sideWord != "max" ) {
                converter::error("#@slaveside — side must be 'min' or 'max'");
            }
            ss.axis = axis;
            ss.sideMax = ( sideWord == "max" );
            iss >> kw;
            if ( kw != "dofs" ) {
                converter::error("#@slaveside — expected 'dofs <list>' after side");
            }
            std::string tok;
            while ( iss >> tok ) {
                if ( tok == "inclusiononly" ) {
                    ss.inclusionOnly = true;
                    continue;
                }
                int dofId = 0;
                try {
                    size_t consumed = 0;
                    dofId = std::stoi(tok, &consumed);
                    if ( consumed != tok.size() ) throw std::invalid_argument(tok);
                } catch ( ... ) {
                    converter::errorf("#@slaveside — expected a dof id (1..6) or 'inclusiononly', got '%s'", tok.c_str());
                }
                if ( dofId < 1 || dofId > 6 ) {
                    converter::errorf("#@slaveside — dof id %d out of range (1..6)", dofId);
                }
                ss.slavedDofs.followedBy(dofId);
            }
            if ( ss.slavedDofs.giveSize() == 0 ) {
                converter::error("#@slaveside — at least one DOF id required after 'dofs'");
            }
            slaveSideSpecs.push_back(ss);
        } else if ( tag == "#@nodebc" ) {
            // #@nodebc <bc_id> face <axis> <min|max> [matrixonly]
            // Tags every emitted node on the chosen face plane with that
            // BoundaryCondition id. Multiple directives stack on the same
            // node (axes/sides may overlap, e.g. a corner). With the optional
            // `matrixonly` keyword only nodes outside every inclusion (the
            // matrix) are tagged — bar/interface nodes on the same face are left
            // free (e.g. embedded-reinforcement pull-out support face).
            NodeBCSpec nb;
            std::string kw, sideWord;
            int axis = 0;
            if ( !( iss >> nb.bcId >> kw >> axis >> sideWord ) || kw != "face" ) {
                converter::error("Malformed #@nodebc — expected '<bc_id> face <axis> <min|max> [matrixonly]'");
            }
            if ( axis < 1 || axis > 3 ) {
                converter::error("#@nodebc — axis must be 1, 2 or 3");
            }
            if ( sideWord != "min" && sideWord != "max" ) {
                converter::error("#@nodebc — side must be 'min' or 'max'");
            }
            if ( nb.bcId < 1 ) {
                converter::error("#@nodebc — bc_id must be >= 1");
            }
            std::string opt;
            while ( iss >> opt ) {
                if ( opt == "matrixonly" ) {
                    nb.matrixOnly = true;
                } else if ( opt == "dofs" ) {
                    int nd = 0;
                    if ( !( iss >> nd ) || nd < 1 ) {
                        converter::error("#@nodebc dofs — expected 'dofs <n> <d1..dn>'");
                    }
                    nb.dofs.resize(nd);
                    for ( int k = 1; k <= nd; ++k ) {
                        int d = 0;
                        if ( !( iss >> d ) || d < 1 || d > 6 ) {
                            converter::error("#@nodebc dofs — each dof must be in 1..6");
                        }
                        nb.dofs.at(k) = d;
                    }
                } else {
                    converter::errorf("Unknown #@nodebc keyword '%s' — expected 'matrixonly' or 'dofs'", opt.c_str());
                }
            }
            nb.axis = axis;
            nb.sideMax = ( sideWord == "max" );
            nodeBCSpecs.push_back(nb);
        } else if ( tag == "#@edgebc" ) {
            // #@edgebc region <id> bc <bc_id>
            // Tags every emitted boundary node on the named region's edge with
            // a pre-defined BoundaryCondition id (resolved via the region's
            // onBoundary query, so it works for any region type).
            EdgeBCSpec eb;
            std::string kwRegion, kwBc;
            if ( !( iss >> kwRegion >> eb.regionId >> kwBc >> eb.bcId ) ||
                 kwRegion != "region" || kwBc != "bc" ) {
                converter::error("Malformed #@edgebc — expected 'region <id> bc <bc_id>'");
            }
            if ( eb.regionId < 1 ) {
                converter::error("#@edgebc — region id must be >= 1");
            }
            if ( eb.bcId < 1 ) {
                converter::error("#@edgebc — bc_id must be >= 1");
            }
            edgeBCSpecs.push_back(eb);
        } else if ( tag == "#@lumpedcapacity" ) {
            // #@lumpedcapacity <0|1>
            int v = 0;
            if ( !( iss >> v ) || ( v != 0 && v != 1 ) ) {
                converter::error("Malformed #@lumpedcapacity — expected '0' or '1'");
            }
            emitLumpedCapacity = ( v == 1 );
        } else if ( tag == "#@material_around" ) {
            // #@material_around <ctl_id> material <m>
            MaterialAroundSpec m;
            std::string kw;
            if ( !( iss >> m.ctlId >> kw >> m.material ) || kw != "material" ) {
                converter::error("Malformed #@material_around — expected '<ctl_id> material <m>'");
            }
            materialAroundSpecs.push_back(m);
        } else if ( tag == "#@inclusionfile" ) {
            // #@inclusionfile <path> itz <t> inside <m> interface <m>
            std::string path;
            iss >> path;
            double itz = 0.0;
            int insideMat = 2;
            int interfaceMat = 3;
            std::string sub;
            while ( iss >> sub ) {
                if ( sub == "itz" ) {
                    iss >> itz;
                } else if ( sub == "inside" ) {
                    iss >> insideMat;
                } else if ( sub == "interface" ) {
                    iss >> interfaceMat;
                } else {
                    converter::errorf("readControlRecords: '#@inclusionfile' unknown sub-keyword '%s'",
                                      sub.c_str());
                }
            }
            this->readInclusionFile(path, itz, insideMat, interfaceMat);
        }
    }
}


void Grid::readInclusionFile(const std::string &path,
                             double itz, int insideMaterial, int interfaceMaterial)
{
    std::ifstream in(path);
    if ( !in ) {
        converter::errorf("Grid::readInclusionFile: cannot open '%s'", path.c_str());
    }

    int sphereCount = 0;
    int diskCount = 0;
    int ellipsoidCount = 0;
    int fibreCount = 0;
    std::string line;
    while ( std::getline(in, line) ) {
        if ( line.empty() || line[0] == '#' ) {
            continue;
        }
        std::istringstream iss(line);
        std::string keyword;
        if ( !( iss >> keyword ) ) {
            continue;
        }

        if ( keyword == "disk" ) {
            // 2D packing-file analog of `sphere` — stored as a SphereInclusionSpec
            // with cz = 0, since the existing in/out classification works for 2D
            // points unchanged (every 2D vertex has z = 0).
            int packingId;
            iss >> packingId;
            std::string kw;
            int sz = 0;
            iss >> kw >> sz;            // "centre" 2
            if ( kw != "centre" || sz != 2 ) {
                converter::errorf("Grid::readInclusionFile: disk line malformed in '%s'", path.c_str());
            }
            SphereInclusionSpec s;
            iss >> s.cx >> s.cy;
            s.cz = 0.0;
            iss >> kw >> s.radius;       // "radius" r
            if ( kw != "radius" ) {
                converter::errorf("Grid::readInclusionFile: disk line malformed (missing radius) in '%s'", path.c_str());
            }
            s.itz = itz;
            s.inside = insideMaterial;
            s.interface_ = interfaceMaterial;
            sphereInclusionSpecs.push_back(s);
            ++diskCount;
        } else if ( keyword == "sphere" ) {
            int packingId;
            iss >> packingId;
            std::string kw;
            int sz = 0;
            iss >> kw >> sz;            // "centre" 3
            if ( kw != "centre" || sz != 3 ) {
                converter::errorf("Grid::readInclusionFile: sphere line malformed in '%s'", path.c_str());
            }
            SphereInclusionSpec s;
            iss >> s.cx >> s.cy >> s.cz;
            iss >> kw >> s.radius;       // "radius" r
            if ( kw != "radius" ) {
                converter::errorf("Grid::readInclusionFile: sphere line malformed (missing radius) in '%s'", path.c_str());
            }
            s.itz = itz;
            s.inside = insideMaterial;
            s.interface_ = interfaceMaterial;
            sphereInclusionSpecs.push_back(s);
            ++sphereCount;
        } else if ( keyword == "ellipsoid" ) {
            ++ellipsoidCount;
        } else if ( keyword == "fibre" ) {
            int packingId;
            iss >> packingId;
            std::string kw;
            int sz = 0;
            iss >> kw >> sz;            // "endpointcoords" 6
            oofem::FloatArray endpoints(sz);
            for ( int i = 1; i <= sz; ++i ) {
                iss >> endpoints.at(i);
            }
            iss >> kw;                  // "diameter"
            double diam = 0.0;
            iss >> diam;
            // Renumber to avoid collisions with `#@fibre`-declared fibres.
            const int newId = static_cast<int>( fibreList.size() ) + 1;
            auto *f = new Fibre(newId, this);
            f->initializeFromCoords(endpoints, diam);
            fibreList.resize(newId, nullptr);
            setFibre(newId, f);
            ++fibreCount;
        }
        // Unknown keywords are ignored to stay forward-compatible.
    }

    if ( ellipsoidCount > 0 ) {
        std::fprintf(stderr,
                     "Warning: Grid::readInclusionFile: %d ellipsoid line(s) in '%s' ignored "
                     "(converter only handles sphere inclusions for material assignment)\n",
                     ellipsoidCount, path.c_str());
    }
    std::printf("readInclusionFile('%s'): %d sphere(s), %d disk(s), %d fibre(s) loaded\n",
                path.c_str(), sphereCount, diskCount, fibreCount);
}


void Grid::rebuildEntityTris()
{
    entityTris.clear();
    for (size_t i = 0; i < tris.size(); ++i) {
        entityTris [ tris [ i ].entType ] [ tris [ i ].entID ].push_back( ( int ) i);
    }
}


double Grid::triArea(int triIndex) const
{
    const Tri &t = tris [ triIndex ];

    oofem::FloatArray x1 = getX(t.n1);
    oofem::FloatArray x2 = getX(t.n2);
    oofem::FloatArray x3 = getX(t.n3);

    oofem::FloatArray a(3), b(3), c(3);

    a.beDifferenceOf(x2, x1);
    b.beDifferenceOf(x3, x1);

    c.beVectorProductOf(a, b);

    return 0.5 * c.computeNorm();
}


double Grid::computePolygonAreaProjected(const oofem::FloatArray &polycoords,
                                         const oofem::FloatArray &xm,
                                         const oofem::FloatArray &r,
                                         const oofem::FloatArray &s) const
{
    int n = polycoords.giveSize() / 3;

    if ( n < 3 ) {
        return 0.0;
    }

    std::vector < double > x(n), y(n);

    for (int i = 0; i < n; ++i) {
        oofem::FloatArray p(3), d(3);
        p.at(1) = polycoords.at(3 * i + 1);
        p.at(2) = polycoords.at(3 * i + 2);
        p.at(3) = polycoords.at(3 * i + 3);

        d.beDifferenceOf(p, xm);

        x [ i ] = d.dotProduct(r);
        y [ i ] = d.dotProduct(s);
    }

    double A = 0.0;
    for (int i = 0; i < n; ++i) {
        int j = ( i + 1 ) % n;
        A += x [ i ] * y [ j ] - x [ j ] * y [ i ];
    }

    return 0.5 * fabs(A);
}


double Grid::tetVolume(int tetIndex) const
{
    const Tet &t = tets [ tetIndex ];

    oofem::FloatArray x1 = getX(t.n1);
    oofem::FloatArray x2 = getX(t.n2);
    oofem::FloatArray x3 = getX(t.n3);
    oofem::FloatArray x4 = getX(t.n4);

    oofem::FloatArray a(3), b(3), c(3), cross(3);

    a.beDifferenceOf(x2, x1);
    b.beDifferenceOf(x3, x1);
    c.beDifferenceOf(x4, x1);

    cross.beVectorProductOf(b, c);

    double vol = fabs(a.dotProduct(cross) ) / 6.0;

    return vol;
}


double Grid::computeTargetArea(int edgeIndex, double le) const
{
    double a = 0.0;

    for (int tetIdx : edgeToTets [ edgeIndex ]) {
        double v = tetVolume(tetIdx);
        a += v / ( 2.0 * le );
    }

    return a;
}


double Grid::giveThicknessForEntity(int entType, int entID) const
{
    auto itT = entityThickness.find(entType);
    if ( itT != entityThickness.end() ) {
        auto itID = itT->second.find(entID);
        if ( itID != itT->second.end() ) {
            return itID->second;
        }
    }
    return defaultThickness;
}


double Grid::edgeLength(const Edge &e) const
{
    oofem::FloatArray xi = getX(e.n1);
    oofem::FloatArray xj = getX(e.n2);

    oofem::FloatArray d(3);
    d.beDifferenceOf(xj, xi);

    return d.computeNorm();
}


void Grid::computeEdgeWidths(double thickness)
{
    edgeWidth.assign(edges.size(), 0.0);

    // PASS 1 — accumulate triangle area to edges
    for (size_t ti = 0; ti < tris.size(); ++ti) {
        double At = triArea(ti);

        const Tri &t = tris [ ti ];

        // edge lengths
        double L1 = ( getX(t.n1) - getX(t.n2) ).computeNorm();
        double L2 = ( getX(t.n2) - getX(t.n3) ).computeNorm();
        double L3 = ( getX(t.n3) - getX(t.n1) ).computeNorm();

        double Lsum = L1 + L2 + L3;

        // contributions
        double A1 = At * L1 / Lsum;
        double A2 = At * L2 / Lsum;
        double A3 = At * L3 / Lsum;

        // find edges and add
        auto addToEdge = [ & ](int nA, int nB, double Ae)
        {
            if ( nA > nB ) {
                std::swap(nA, nB);
            }

            for (size_t ei = 0; ei < edges.size(); ++ei) {
                if ( edges [ ei ].n1 == nA && edges [ ei ].n2 == nB ) {
                    edgeWidth [ ei ] += Ae;
                    break;
                }
            }
        };

        addToEdge(t.n1, t.n2, A1);
        addToEdge(t.n2, t.n3, A2);
        addToEdge(t.n3, t.n1, A3);
    }

    // PASS 2 — convert area to width
    for (size_t ei = 0; ei < edges.size(); ++ei) {
        double Le = edgeLength(edges [ ei ]);
        edgeWidth [ ei ] /= ( Le );
        edgeWidth [ ei ] *= 2.;
    }
}


void Grid::buildEdges(const std::vector < Tri > & tris,
                      const std::vector < Tet > & tets,
                      std::vector < Edge > & edges)
{
    std::map < std::pair < int, int >, int > edgeMap;
    edges.clear();

    auto addEdge = [ & ](int a, int b, int triIdx, int tetIdx)
    {
        if ( a > b ) {
            std::swap(a, b);
        }
        auto key = std::make_pair(a, b);

        auto it = edgeMap.find(key);
        if ( it == edgeMap.end() ) {
            Edge e;
            e.n1 = a;
            e.n2 = b;
            if ( triIdx >= 0 ) {
                e.tri1 = triIdx;
            }
            if ( tetIdx >= 0 ) {
                e.tet1 = tetIdx;
            }

            edges.push_back(e);
            edgeMap [ key ] = ( int ) edges.size() - 1;
        } else {
            Edge &e = edges [ it->second ];
            if ( triIdx >= 0 ) {
                if ( e.tri1 < 0 ) {
                    e.tri1 = triIdx;
                } else {
                    e.tri2 = triIdx;
                }
            }
            if ( tetIdx >= 0 ) {
                if ( e.tet1 < 0 ) {
                    e.tet1 = tetIdx;
                } else {
                    e.tet2 = tetIdx;
                }
            }
        }
    };

    // --- triangles ---
    for (int i = 0; i < ( int ) tris.size(); ++i) {
        const auto &t = tris [ i ];
        addEdge(t.n1, t.n2, i, -1);
        addEdge(t.n2, t.n3, i, -1);
        addEdge(t.n3, t.n1, i, -1);
    }

    // --- tetrahedra ---
    for (int i = 0; i < ( int ) tets.size(); ++i) {
        const auto &t = tets [ i ];
        addEdge(t.n1, t.n2, -1, i);
        addEdge(t.n1, t.n3, -1, i);
        addEdge(t.n1, t.n4, -1, i);
        addEdge(t.n2, t.n3, -1, i);
        addEdge(t.n2, t.n4, -1, i);
        addEdge(t.n3, t.n4, -1, i);
    }
}

void Grid::writeLiveLoads(std::ostream &out, int &bcID)
{
    const size_t n = nodes.size();

    for (size_t i = 0; i < n; ++i) {
        if ( loadNodeSetID [ i ] < 0 ) {
            continue;
        }

        out << "NodalLoad " << bcID++
            << " loadTimeFunction " << loadNodeLtf [ i ]
            << " dofs 3 1 2 3"
            << " components 3 "
            << std::scientific
            << loadFx [ i ] << " "
            << loadFy [ i ] << " "
            << loadFz [ i ]
            << " set " << loadNodeSetID [ i ]
            << "\n";
    }
}

void Grid::computeNodalAreasOnTriEntity(int entType, int entID, std::vector < double > & A) const
{
    A.assign(nodes.size(), 0.0);

    auto itT = entityTris.find(entType);
    if ( itT == entityTris.end() ) {
        return;
    }

    auto itID = itT->second.find(entID);
    if ( itID == itT->second.end() ) {
        return;
    }

    for (int ti : itID->second) {
        const Tri &tr = tris [ ti ];
        double At = triArea(ti);

        A [ nodeIndex.at(tr.n1) ] += At / 3.0;
        A [ nodeIndex.at(tr.n2) ] += At / 3.0;
        A [ nodeIndex.at(tr.n3) ] += At / 3.0;
    }
}


int Grid::instanciateYourselfFromT3d(const std::string &t3d, const std::string &control)
{
    this->controlFileName = control;

    // 1) read mesh
    if ( !readT3d(t3d, nodes, tris, tets) ) {
        converter::error("Failed to read T3d file");
    }

    bool is3D = !tets.empty();

    // build node index (only once needed)
    nodeIndex.clear();
    nodeIndex.reserve(nodes.size() );
    for (size_t i = 0; i < nodes.size(); ++i) {
        nodeIndex [ nodes [ i ].id ] = ( int ) i;
    }

    //Preprocess based on mesh type
    if ( is3D ) {
        // construct boundary triangles if missing
        if ( tris.empty() ) {
            buildBoundaryTrisFromTets();
            rebuildEntityTris();
        }
    } else {
        // existing surface logic
        buildCurveSegsFromTris();
    }

    // Use edges of triangles/tretras for lattice elemenst
    buildEdges(tris, tets, edges);

    //Read control commands to generate oofem input
    readControlRecords();


    // Carry out modifications to the geometry
    if ( is3D ) {
        buildEdgeAdjacency3D();
    }

    // -------------------------------------------------
    // 5) OUTPUT INFO
    // -------------------------------------------------

    int nNodes = ( int ) nodes.size();
    int nElems = ( int ) edges.size();

    int bnd = 0, interior = 0;
    for ( const auto &e : edges ) {
        ( e.tri2 < 0 ? bnd : interior )++;
    }

    printf("T3D mesh: %d nodes, %zu triangles, %zu tetrahedra, %d edges (%d boundary, %d interior)\n",
           nNodes, tris.size(), tets.size(), nElems, bnd, interior);
    return 1;
}


void Grid::computeNodalLengthsOnCurve(int curveID, std::vector < double > & L) const
{
    L.assign(nodes.size(), 0.0);

    auto it = curveToSegIdx.find(curveID);
    if ( it == curveToSegIdx.end() ) {
        return;
    }

    for (int si : it->second) {
        const CurveSeg &s = curveSegs [ si ];
        const double len = segLength(s.n1, s.n2);

        auto it1 = nodeIndex.find(s.n1);
        auto it2 = nodeIndex.find(s.n2);
        if ( it1 == nodeIndex.end() || it2 == nodeIndex.end() ) {
            converter::errorf("Missing nodeIndex for segment (%d, %d) on curve %d",
                              s.n1, s.n2, curveID);
        }

        L [ it1->second ] += 0.5 * len;
        L [ it2->second ] += 0.5 * len;
    }
}


std::set < int > Grid::collectBCNodes(const BCRequest &bc) const
{
    std::set < int > result;

    // interior nodes (classified by t3d to the entity itself).
    auto tIt = entityNodes.find(bc.entType);
    if ( tIt != entityNodes.end() ) {
        auto idIt = tIt->second.find(bc.entID);
        if ( idIt != tIt->second.end() ) {
            result.insert(idIt->second.begin(), idIt->second.end() );
        }
    }

    // For 2D entities (surface=3, patch=5, shell=6) the boundary curve nodes and
    // their endpoint vertices are classified to the curve/vertex, not the patch,
    // so the lookup above misses them. Walk the triangles classified to the entity
    // to also pick up every node that touches the patch's mesh (mirrors the LOAD
    // path in prepareLiveLoadSets via computeNodalAreasOnTriEntity).
    if ( bc.entType == 3 || bc.entType == 5 || bc.entType == 6 ) {
        auto trIt = entityTris.find(bc.entType);
        if ( trIt != entityTris.end() ) {
            auto trIdIt = trIt->second.find(bc.entID);
            if ( trIdIt != trIt->second.end() ) {
                for ( int ti : trIdIt->second ) {
                    const Tri &tr = tris [ ti ];
                    result.insert(tr.n1);
                    result.insert(tr.n2);
                    result.insert(tr.n3);
                }
            }
        }
    }

    // add endpoint vertices if curve
    for (int vid : bc.extraVertices) {
        auto vIt = entityNodes.find(1);
        if ( vIt != entityNodes.end() ) {
            auto idIt = vIt->second.find(vid);
            if ( idIt != vIt->second.end() ) {
                result.insert(idIt->second.begin(), idIt->second.end() );
            }
        }
    }

    return result;
}

double Grid::segLength(int n1, int n2) const
{
    const Node &a = nodes.at(nodeIndex.at(n1) );
    const Node &b = nodes.at(nodeIndex.at(n2) );
    const double dx = b.x - a.x, dy = b.y - a.y, dz = b.z - a.z;
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}


oofem::FloatArray Grid::getX(int nodeID) const
{
    auto it = nodeIndex.find(nodeID);
    if ( it == nodeIndex.end() ) {
        converter::errorf("getX: nodeID %d not found in nodeIndex", nodeID);
    }

    const Node &n = nodes [ it->second ];
    oofem::FloatArray x(3);
    x.at(1) = n.x;
    x.at(2) = n.y;
    x.at(3) = n.z;
    return x;
}

oofem::FloatArray Grid::triNormal(int triIndex) const
{
    const Tri &t = tris [ triIndex ];

    oofem::FloatArray x1 = getX(t.n1);
    oofem::FloatArray x2 = getX(t.n2);
    oofem::FloatArray x3 = getX(t.n3);

    oofem::FloatArray a(3), b(3), n(3);

    a.beDifferenceOf(x2, x1);
    b.beDifferenceOf(x3, x1);
    n.beVectorProductOf(a, b);
    n.normalize();

    return n;
}


int Grid::instanciateYourselfFromQhull(const std::string &controlFile,
                                       const char *nodeFileName,
                                       const char *voronoiFileName)
{
    controlFileName = controlFile;
    randomInteger   = -time(NULL);
    periodicityFlag.resize(3);
    periodicityFlag.zero();
    gridType = _3dSM; // default; overridden by #@grid if present

    readControlRecords();

    // #@perflag may have resized periodicityFlag to a size ≠ 3 (the 2D
    // form `#@perflag 2 px py` produces a size-2 array). Pad to 3 entries
    // for the qhull writers; resizeWithValues preserves the parsed entries
    // (plain resize zeroes them).
    if ( periodicityFlag.giveSize() != 3 ) {
        periodicityFlag.resizeWithValues(3);
    }

    if ( delaunayLocalizer == nullptr ) {
        delaunayLocalizer = new OctreeGridLocalizer(1, this, 0);
    }
    if ( voronoiLocalizer == nullptr ) {
        voronoiLocalizer = new OctreeGridLocalizer(1, this, 1);
    }
    if ( reinforcementLocalizer == nullptr ) {
        reinforcementLocalizer = new OctreeGridLocalizer(1, this, 2);
    }

    // read Delaunay vertices
    std::ifstream vertexField(nodeFileName);
    if ( !vertexField.is_open() ) {
        converter::errorf("instanciateYourselfFromQhull: Unable to open node file %s", nodeFileName);
    }
    vertexField.precision(16);

    // The first integer in mesh.nodes is the spatial dimension qhull was
    // invoked with. We respect it so 2D point sets (`#@domain 2` on the
    // generator side) round-trip cleanly: vertices are stored internally as
    // 3D with z = 0, and only `give2DSMOutput` strips the z column.
    int nDelaunayVertices;
    vertexField >> spatialDim >> nDelaunayVertices;
    if ( spatialDim != 2 && spatialDim != 3 ) {
        converter::errorf("instanciateYourselfFromQhull: mesh.nodes header dim must be 2 or 3, got %d", spatialDim);
    }
    oofem::FloatArray coords(3);
    coords.zero();

    delaunayVertexList.resize(nDelaunayVertices, nullptr);
    for (int i = 0; i < nDelaunayVertices; ++i) {
        bool ok = (spatialDim == 3)
            ? static_cast<bool>( vertexField >> coords.at(1) >> coords.at(2) >> coords.at(3) )
            : static_cast<bool>( vertexField >> coords.at(1) >> coords.at(2) );
        if ( !ok ) {
            converter::errorf("instanciateYourselfFromQhull: failed to read coordinates for vertex %d", i + 1);
        }
        if ( spatialDim == 2 ) {
            coords.at(3) = 0.;
        }
        auto *v = new Vertex(i + 1, this);
        v->setCoordinates(coords);
        setDelaunayVertex(i + 1, v);
    }
    delaunayLocalizer->init(true);
    resolveControlVertices();
    printf("Finished Delaunay vertices (%d)\n", nDelaunayVertices);

    // read Voronoi vertices and Delaunay lines
    std::ifstream voronoiField(voronoiFileName);
    if ( !voronoiField.is_open() ) {
        converter::errorf("instanciateYourselfFromQhull: Unable to open voronoi file %s", voronoiFileName);
    }
    voronoiField.precision(16);

    int nVoronoiVertices = 0;
    int voronoiDim;
    voronoiField >> voronoiDim >> nVoronoiVertices;

    voronoiVertexList.resize(nVoronoiVertices, nullptr);
    for (int i = 0; i < nVoronoiVertices; ++i) {
        bool ok = (spatialDim == 3)
            ? static_cast<bool>( voronoiField >> coords.at(1) >> coords.at(2) >> coords.at(3) )
            : static_cast<bool>( voronoiField >> coords.at(1) >> coords.at(2) );
        if ( !ok ) {
            converter::errorf("Voronoi file: unexpected EOF reading vertex %d/%d", i + 1, nVoronoiVertices);
        }
        if ( spatialDim == 2 ) {
            coords.at(3) = 0.;
        }
        auto *v = new Vertex(i + 1, this);
        v->setCoordinates(coords);
        setVoronoiVertex(i + 1, v);
    }
    if ( voronoiLocalizer ) {
        // Two-arg init with nodeType=1 so the localiser actually indexes Voronoi
        // vertices; the single-arg overload defaults to nodeType=0 (Delaunay),
        // which silently miscategorises the localiser and causes downstream
        // periodic-partner lookups to return 0 matches.
        static_cast< OctreeGridLocalizer * >(voronoiLocalizer)->init(true, /*nodeType=*/ 1);
    }
    printf("Finished Voronoi vertices (%d)\n", nVoronoiVertices);

    int nDelaunayLines;
    voronoiField >> nDelaunayLines;

    delaunayLineList.resize(nDelaunayLines, nullptr);
    voronoiLineList.reserve(100 * nDelaunayLines);
    int voronoiLineCounter = 0;

    for (int i = 0; i < nDelaunayLines; ++i) {
        int size = 0;
        voronoiField >> size;

        oofem::IntArray delaunayNodes(2);
        voronoiField >> delaunayNodes.at(1) >> delaunayNodes.at(2);
        delaunayNodes.at(1) += 1;
        delaunayNodes.at(2) += 1;

        auto *delaunayLine = new Line(i + 1, this);
        delaunayLine->setVertices(delaunayNodes);
        this->giveDelaunayVertex(delaunayNodes.at(1))->setLocalLine(i + 1);
        this->giveDelaunayVertex(delaunayNodes.at(2))->setLocalLine(i + 1);

        const int nVorNodes = size - 2;
        oofem::IntArray voronoiNodes(nVorNodes);
        for (int k = 0; k < nVorNodes; ++k) {
            voronoiField >> voronoiNodes.at(k + 1);
        }
        delaunayLine->updateCrossSectionVertices(voronoiNodes);

        oofem::IntArray nodesA(2);
        for (int m = 0; m < nVorNodes; ++m) {
            nodesA.at(1) = voronoiNodes.at(m + 1);
            nodesA.at(2) = ( m < nVorNodes - 1 ) ? voronoiNodes.at(m + 2) : voronoiNodes.at(1);

            oofem::IntArray localVoronoiLines;
            if ( nodesA.at(1) != 0 ) {
                this->giveVoronoiVertex(nodesA.at(1))->giveLocalLines(localVoronoiLines);
            } else if ( nodesA.at(2) != 0 ) {
                this->giveVoronoiVertex(nodesA.at(2))->giveLocalLines(localVoronoiLines);
            } else {
                std::fprintf(stderr, "error: cannot have two zero Voronoi nodes\n");
                std::exit(1);
            }

            bool exists = false;
            for (int k = 0; k < localVoronoiLines.giveSize(); ++k) {
                const int lid = localVoronoiLines.at(k + 1);
                oofem::IntArray localVertices;
                this->giveVoronoiLine(lid)->giveLocalVertices(localVertices);
                const bool same =
                    ( localVertices.at(1) == nodesA.at(1) && localVertices.at(2) == nodesA.at(2) ) ||
                    ( localVertices.at(1) == nodesA.at(2) && localVertices.at(2) == nodesA.at(1) );
                if ( same ) {
                    exists = true;
                    this->giveVoronoiLine(lid)->updateCrossSectionVertices(delaunayNodes);
                    this->giveVoronoiLine(lid)->updateCrossSectionElement(i + 1);
                    delaunayLine->updateCrossSectionElement(lid);
                    break;
                }
            }

            if ( !exists ) {
                const int newId = ++voronoiLineCounter;
                auto *vorLine = new Line(newId, this);
                vorLine->setVertices(nodesA);
                vorLine->updateCrossSectionVertices(delaunayNodes);
                vorLine->updateCrossSectionElement(i + 1);
                delaunayLine->updateCrossSectionElement(newId);
                converter::put1_replace(voronoiLineList, newId, vorLine);
                if ( nodesA.at(1) != 0 ) {
                    this->giveVoronoiVertex(nodesA.at(1))->setLocalLine(newId);
                }
                if ( nodesA.at(2) != 0 ) {
                    this->giveVoronoiVertex(nodesA.at(2))->setLocalLine(newId);
                }
            }
        }

        converter::put1_replace(delaunayLineList, i + 1, delaunayLine);
    }

    printf("Finished Delaunay and Voronoi lines\n");

    // build cell vertex lists (needed for VTK output)
    oofem::IntArray localLines, crossSectionNodes;
    for (int i = 0; i < nDelaunayVertices; i++) {
        this->giveDelaunayVertex(i + 1)->giveLocalLines(localLines);
        for (int m = 0; m < localLines.giveSize(); m++) {
            this->giveDelaunayLine(localLines.at(m + 1))->giveCrossSectionVertices(crossSectionNodes);
            this->giveDelaunayVertex(i + 1)->updateCellVertices(crossSectionNodes);
        }
    }

    // Discretise any fibres declared via #@fibre directives.
    this->discretizeFibres();

    return 1;
}




void
Grid::discretizeFibres()
{
    const int nfibre = giveNumberOfFibres();
    if ( nfibre == 0 ) return;

    Line *beamLine, *linkLine;
    oofem::IntArray beamNodes(2), linkNodes(2);
    oofem::FloatArray coordP1, coordP2;
    int beamElementCounter = converter::size1(latticeBeamList);
    int linkElementCounter = converter::size1(latticeLinkList);

    printf("Generating beam and link elements for fibres\n");

    for ( int i = 1; i <= nfibre; i++ ) {
        const double fibreDiameter = giveFibre(i)->giveDiameter();
        oofem::FloatArray fibreDirection = giveFibre(i)->giveDirectionVector();

        // Reinforcement-node placement: nodes sit at the centre of the cross-section
        // where the fibre intersects each Voronoi cell along its length.
        giveFibre(i)->discretize();

        const int numberOfReinforcementNodes = giveFibre(i)->giveNumberOfReinforcementNodes();
        const int numberOfBeams = numberOfReinforcementNodes - 1;
        const int numberOfLinks = numberOfReinforcementNodes;

        const int indexOfLinkElements = converter::size1(latticeLinkList);
        const int indexOfBeamElements = converter::size1(latticeBeamList);
        latticeLinkList.resize(indexOfLinkElements + numberOfLinks, nullptr);
        latticeBeamList.resize(indexOfBeamElements + numberOfBeams, nullptr);

        for ( int j = 1; j <= numberOfBeams; j++ ) {
            beamElementCounter++;
            beamLine = ( Line * ) ( Line(beamElementCounter + 1, this).ofType() );
            setLatticeBeam(beamElementCounter, beamLine);
            beamNodes.at(1) = giveFibre(i)->giveReinforcementNodeNumber(j);
            beamNodes.at(2) = giveFibre(i)->giveReinforcementNodeNumber(j + 1);
            beamLine->setVertices(beamNodes);
            giveReinforcementNode(beamNodes.at(1))->setLocalLine(beamElementCounter);
            giveReinforcementNode(beamNodes.at(2))->setLocalLine(beamElementCounter);
            beamLine->setDiameter(fibreDiameter);
            beamLine->setDirectionVector(fibreDirection);
        }

        for ( int j = 1; j <= numberOfLinks; j++ ) {
            linkElementCounter++;
            linkLine = ( Line * ) ( Line(linkElementCounter + 1, this).ofType() );
            setLatticeLink(linkElementCounter, linkLine);
            linkNodes.at(1) = giveFibre(i)->giveReinforcementNodeNumber(j);
            linkNodes.at(2) = giveFibre(i)->giveDelaunayNodeNumber(j);
            linkLine->setVertices(linkNodes);

            giveInterNode(giveFibre(i)->giveIntersectionPointNumber(j))->giveCoordinates(coordP1);
            giveInterNode(giveFibre(i)->giveIntersectionPointNumber(j + 1))->giveCoordinates(coordP2);
            linkLine->setAssociatedLength(Fibre::computeDistance(coordP1, coordP2));

            giveReinforcementNode(linkNodes.at(1))->setLocalLink(linkElementCounter);
            giveDelaunayVertex(linkNodes.at(2))->setLocalLink(linkElementCounter);

            linkLine->setDiameter(fibreDiameter);
            linkLine->setDirectionVector(fibreDirection);
            linkLine->setEndLength(giveFibre(i)->giveEndLength(j));
        }
    }
}

Vertex *Grid::createReinfNode(oofem::FloatArray coordR)
// function to create reinforcement nodes, directly with global index in the grid (not only for the fibre...)
{
    int index(this->giveNumberOfReinforcementNode() + 1);
    reinforcementNodeList.resize(index, nullptr);

    Vertex *reinforcementNode;
    reinforcementNode = ( Vertex * ) ( Vertex(index, this).ofType() );
    reinforcementNode->setCoordinates(coordR);
    setReinforcementNode(index, reinforcementNode);

    return reinforcementNode;
};

Vertex *Grid::createInterNode(oofem::FloatArray coordS)
// function to create reinforcement nodes, directly with global index in the grid (not only for the fibre...)
{
    int index(this->giveNumberOfInterNodes() + 1);
    interNodeList.resize(index, nullptr);

    Vertex *interNode;
    interNode = ( Vertex * ) ( Vertex(index, this).ofType() );
    interNode->setCoordinates(coordS);
    setInterNode(index, interNode);
    return interNode;
};



Vertex * Grid::giveVertex(int n) {
    return converter::require_at1(vertexList, n, "giveVertex");
}


Curve * Grid::giveCurve(int n) {
    return converter::require_at1(curveList, n, "giveCurve");
}


Surface * Grid::giveSurface(int n) {
    return converter::require_at1(surfaceList, n, "giveSurface");
}


Region * Grid::giveRegion(int n) {
    return converter::require_at1(regionList, n, "giveRegion");
}


Inclusion * Grid::giveInclusion(int n) {
    return converter::require_at1(inclusionList, n, "giveInclusion");
}


Fibre * Grid::giveFibre(int n) {
    return converter::require_at1(fibreList, n, "giveFibre");
}


Line * Grid::giveDelaunayLine(int n) {
    return converter::require_at1(delaunayLineList, n, "giveDelaunayLine");
}


Line * Grid::giveVoronoiLine(int n) {
    return converter::require_at1(voronoiLineList, n, "giveVoronoiLine");
}


Vertex * Grid::giveDelaunayVertex(int n) {
    return converter::require_at1(delaunayVertexList, n, "giveDelaunayVertex");
}


Vertex * Grid::giveVoronoiVertex(int n) {
    return converter::require_at1(voronoiVertexList, n, "giveVoronoiVertex");
}

Vertex * Grid::giveReinforcementNode(int n) {
    return converter::require_at1(reinforcementNodeList, n, "giveReinforcementNode");
}

Line * Grid::giveLatticeBeam(int n) {
    return converter::require_at1(latticeBeamList, n, "giveLatticeBeam");
}

Line * Grid::giveLatticeLink(int n) {
    return converter::require_at1(latticeLinkList, n, "giveLatticeLink");
}

Vertex * Grid::giveInterNode(int n) {
    return converter::require_at1(interNodeList, n, "giveInterNode");
}

// --- Resize helpers ---
void Grid::resizeDelaunayLines(int newSize) {
    converter::ensure_size1(delaunayLineList, newSize);
}

void Grid::resizeVoronoiLines(int newSize) {
    converter::ensure_size1(voronoiLineList, newSize);
}

void Grid::resizeDelaunayVertices(int newSize) {
    converter::ensure_size1(delaunayVertexList, newSize);
}

void Grid::resizeVoronoiVertices(int newSize) {
    converter::ensure_size1(voronoiVertexList, newSize);
}

// --- Set helpers ---
void Grid::setDelaunayVertex(int i, Vertex *obj) {
    converter::put1(delaunayVertexList, i, obj);
}

void Grid::setVoronoiVertex(int i, Vertex *obj) {
    converter::put1(voronoiVertexList, i, obj);
}

void Grid::setVoronoiLine(int i, Line *obj) {
    converter::put1(voronoiLineList, i, obj);
}

void Grid::setDelaunayLine(int i, Line *obj) {
    converter::put1(delaunayLineList, i, obj);
}


void Grid::setVertex(int i, Vertex *obj) {
    converter::put1(vertexList, i, obj);
}

void Grid::setCurve(int i, Curve *obj) {
    converter::put1(curveList, i, obj);
}

void Grid::setSurface(int i, Surface *obj) {
    converter::put1(surfaceList, i, obj);
}

void Grid::setRegion(int i, Region *obj) {
    converter::put1(regionList, i, obj);
}

void Grid::setInclusion(int i, Inclusion *obj) {
    converter::put1(inclusionList, i, obj);
}

void Grid::setFibre(int i, Fibre *obj) {
    converter::put1(fibreList, i, obj);
}

void Grid::setReinforcementNode(int i, Vertex *obj) {
    converter::put1(reinforcementNodeList, i, obj);
}

void Grid::setLatticeBeam(int i, Line *obj) {
    converter::put1(latticeBeamList, i, obj);
}

void Grid::setLatticeLink(int i, Line *obj) {
    converter::put1(latticeLinkList, i, obj);
}

void Grid::setInterNode(int i, Vertex *obj) {
    converter::put1(interNodeList, i, obj);
}


int Grid::generateOutput()
{
    oofem::FloatArray boundaries;
    //Could be extended to multiple boundaries later
    this->giveRegion(1)->defineBoundaries(boundaries);
    this->giveRegion(1)->findOutsiders(boundaries);

    return 1;
}


void
Grid::orderDelaunayCrossSectionVertices(int elementNumber)
{
    oofem::FloatArray coordsA(3), coordsB(3);
    oofem::IntArray vertices, crossSectionVertices;
    this->giveVoronoiLine(elementNumber)->giveLocalVertices(vertices);
    this->giveVoronoiLine(elementNumber)->giveCrossSectionVertices(crossSectionVertices);
    int size = crossSectionVertices.giveSize();

    if ( size <= 3 ) {
        return;
    }

    //Generate local coordinate system. Normal is given by axis of element.

    for ( int i = 0; i < 3; i++ ) {
        coordsA.at(i + 1) =  this->giveVoronoiVertex(vertices.at(1) )->giveCoordinate(i + 1);
        coordsB.at(i + 1) =  this->giveVoronoiVertex(vertices.at(2) )->giveCoordinate(i + 1);
    }

    //Construct an initial temporary local coordinate system
    oofem::FloatArray n(3), s(3), t(3);

    for ( int i = 0; i < 3; i++ ) {
        n.at(i + 1) = coordsB.at(i + 1) - coordsA.at(i + 1);
    }

    // Compute midpoint
    oofem::FloatArray midPoint(3);
    for ( int i = 0; i < 3; i++ ) {
        midPoint.at(i + 1) = 0.5 * ( coordsB.at(i + 1) + coordsA.at(i + 1) );
    }

    double length  = sqrt(pow(n.at(1), 2.) + pow(n.at(2), 2.) + pow(n.at(3), 2.) );

    if ( length < 1.e-20 ) {
        std::fprintf(stderr, "warning: degenerate normal — orientation unchanged\n");
        return;
    }

    for ( int i = 0; i < 3; i++ ) {
        n.at(i + 1) /= length;
    }

    //Create t and s
    if ( n.at(1) == 0 ) {
        s.at(1) = 0.;
        s.at(2) = n.at(3);
        s.at(3) = -n.at(2);
    } else if ( n.at(2) == 0 ) {
        s.at(1) = n.at(3);
        s.at(2) = 0.;
        s.at(3) = -n.at(1);
    } else {
        s.at(1) = n.at(2);
        s.at(2) = -n.at(1);
        s.at(3) = 0.;
    }

    s.normalize();

    t.beVectorProductOf(n, s);
    t.normalize();

    //Set up rotation matrix
    oofem::FloatMatrix lcs(3, 3);

    for ( int i = 1; i <= 3; i++ ) {
        lcs.at(1, i) = n.at(i);
        lcs.at(2, i) = s.at(i);
        lcs.at(3, i) = t.at(i);
    }

    //Calculate the local coordinates of the polygon vertices
    oofem::FloatArray help(3), test(3);
    oofem::FloatArray lpc(3 *size);
    for ( int k = 0; k < size; k++ ) {
        for ( int n = 0; n < 3; n++ ) {
            help(n) = this->giveDelaunayVertex(crossSectionVertices.at(k + 1) )->giveCoordinate(n + 1);
        }

        test.beProductOf(lcs, help);
        for ( int n = 0; n < 3; n++ ) {
            lpc(3 * k + n) = test(n);
        }
    }

    //Check now the order

    int j, k, count = 0;
    double z;
    oofem::FloatArray tempCoords(3);
    int temp;

    for ( int i = 0; i < size; i++ ) {
        j = ( i + 1 ) % size;
        k = ( i + 2 ) % size;
        z  = ( lpc.at(3 * j + 2) - lpc.at(3 * i + 2) ) * ( lpc.at(3 * k + 3) - lpc.at(3 * j + 3) );
        z -= ( lpc.at(3 * j + 3) - lpc.at(3 * i + 3) ) * ( lpc.at(3 * k + 2) - lpc.at(3 * j + 2) );
        if ( z < 0 && count <= 0 ) {//clockwise
            count--;
        } else if ( z > 0  && count >= 0 ) {    //counter clockwise
            count++;
        } else if ( ( z < 0 && count > 0 ) || ( z > 0 && count < 0 ) ) {         //detected problem
            //swap data points j and k and start over
            for ( int n = 0; n < 3; n++ ) {
                tempCoords.at(n + 1) = lpc.at(3 * j + n + 1);
                lpc.at(3 * j + n + 1) = lpc.at(3 * k + n + 1);
                lpc.at(3 * k + n + 1) =  tempCoords.at(n + 1);
            }
            temp = crossSectionVertices.at(j + 1);
            crossSectionVertices.at(j + 1) = crossSectionVertices.at(k + 1);
            crossSectionVertices.at(k + 1) = temp;

            i = 0;
            count = 0;
        }
    }

    this->giveVoronoiLine(elementNumber)->setCrossSectionVertices(crossSectionVertices);

    return;
}



void Grid::giveOutput(const std::string &fileName)
{
    printf("Writing outputs\n");
    giveOofemOutput(fileName);

    if ( emitVtkOutput ) {
        // Write one Delaunay-element VTU per structural material actually
        // declared in control.in (nmat), not a fixed matrix/inclusion/interface
        // triple — meshes with a single material then get a single mat1 file.
        int nmat = 1;
        std::ifstream ctrl(controlFileName);
        std::string tok;
        while ( ctrl >> tok ) {
            if ( tok == "nmat" ) {
                ctrl >> nmat;
                break;
            }
        }
        giveVtkOutput2(fileName, nmat);
    }
    if ( emitPovOutput ) {
        givePOVOutput(fileName);
    }
}

void Grid::giveOofemOutput(const std::string &fileName)
{
    //Start with oofem output
    printf("Writing OOFEM input file\n");
    if ( gridType == _3dSM ) { //Base implementation
        project3DVoronoiVerticesToNotches();
        give3DSMOutput(fileName);
    } else if ( gridType == _3dTM ) { //Base implementation
        project3DVoronoiVerticesToNotches();
        give3DTMOutput(fileName);
    } else if ( gridType == _2dSM ) {
        project2DVoronoiVerticesToNotches();
        project2DVoronoiVerticesToHoles();
        give2DSMOutput(fileName);
    } else if ( gridType == _2dTM ) {
        project2DVoronoiVerticesToNotches();
        project2DVoronoiVerticesToHoles();
        give2DTMOutput(fileName);
    } else if ( gridType == _2dSMTM ) {
        give2DSMTMOutput(fileName);
    } else {
        converter::error("Unknown grid type\n");
    }
    return;
};


void Grid::give2DSMTMOutput(const std::string &fileName)
{
    // Combined SM+TM run: write both input files from one shared node/element
    // numbering, so the SM records can reference TM ids and vice versa (mirrors
    // the single-pass 2015 triangle2oofem). NUMBER both domains first, then EMIT
    // both: numberSM2D fills smElemForEdge, numberTM2D fills tmElemForEdge and
    // tmRimNodeForEdge, so every cross-reference map exists before either file is
    // written. The coupling DIRECTION (Neumann transport→mechanical, Dirichlet
    // mechanical→transport, or both) therefore no longer dictates a write order.
    if ( tmControlFileName.empty() ) {
        converter::error("#@grid 2dSMTM requires #@tmcontrol <path> (the TM control template)");
    }
    project2DVoronoiVerticesToNotches();
    project2DVoronoiVerticesToHoles();

    // Derive oofem.sm.in / oofem.tm.in from the base output name (oofem.in).
    std::string base = fileName;
    const size_t dot = base.rfind(".in");
    const std::string stem = ( dot != std::string::npos ) ? base.substr(0, dot) : base;
    const std::string smOut = stem + ".sm.in";
    const std::string tmOut = stem + ".tm.in";

    // Number both domains (no file I/O, no template needed) — this populates all
    // cross-reference maps.
    SMNumbering2D smNb;
    TMNumbering2D tmNb;
    numberSM2D(smNb);
    numberTM2D(tmNb);

    // Emit each file from its own control template. The SM control is the file
    // the converter was invoked on; the TM control comes from #@tmcontrol.
    // emit*2D read `controlFileName` for their copy-through template, so swap it
    // per writer.
    const std::string smControl = controlFileName;
    emitSM2D(smNb, smOut);
    controlFileName = tmControlFileName;
    emitTM2D(tmNb, tmOut);
    controlFileName = smControl;
}

void Grid::giveOutputT3d(const std::string &fileName)
{
    int bcID = 1;

    // Prepare BC and load sets first
    prepareBCSets();
    prepareLiveLoadSets();

    int nLoads = 0;
    for (int sid : loadNodeSetID) {
        if ( sid >= 0 ) {
            ++nLoads;
        }
    }

    int nBCs = 0;
    for (const auto &bc : bcRequests) {
        if ( bc.setID >= 0 ) {
            ++nBCs;
        }
    }

    int totalNBC = nLoads + nBCs;
    int nSets = ( int ) generatedNodeSets.size();

    printf("Writing OOFEM input file\n");

    std::ifstream ctrl(controlFileName);
    std::ofstream out(fileName);

    if ( !ctrl ) {
        converter::error("Cannot open control file");
    }
    if ( !out ) {
        converter::error("Cannot open output file");
    }

    std::string line;
    bool injected = false;

    const int nNodes = ( int ) nodes.size();
    int nRebarSegs = 0, nRebarLinks = 0;
    computeRebarCounts(nRebarSegs, nRebarLinks);
    const int nElems = ( int ) edges.size() + nRebarSegs + nRebarLinks;

    while ( std::getline(ctrl, line) ) {
        std::string t = line;
        size_t pos = t.find_first_not_of(" \t");
        if ( pos != std::string::npos ) {
            t.erase(0, pos);
        } else {
            t.clear();
        }

        if ( !injected && t.rfind("ncrosssect", 0) == 0 ) {
            std::istringstream iss(t);
            std::string token;

            out << "ndofman " << nNodes
                << " nelem " << nElems << " ";

            while ( iss >> token ) {
                if ( token == "nbc" ) {
                    out << "nbc " << totalNBC << " ";
                    iss >> token; // skip old value
                } else if ( token == "nset" ) {
                    out << "nset " << nSets << " ";
                    iss >> token; // skip old value
                } else {
                    out << token << " ";
                }
            }

            out << "\n";

            int eid = 1;
            writeT3dNodesOofem(out);
            writeT3dElemsOofem(out, eid);
            writeT3dRebarOofem(out, eid);

            injected = true;
            continue;
        }


        if ( t.rfind("#@INSERT_CROSSSECTION", 0) == 0 ) {
            if ( use3DFrameSection ) {
                out << "latticecs 1 material 1 shape 1 radius "
                    << std::scientific << frameRadius
                    << "\n";
            } else {
                converter::error("Encountered #@INSERT_CROSSSECTION but use3DFrameSection is false");
            }
            continue;
        }



        if ( t.rfind("#@INSERT_LIVELOADS", 0) == 0 ) {
            writeLiveLoads(out, bcID);
            writeBCRecords(out, bcID);
            continue;
        }

        if ( t.rfind("#@INSERT_SETS", 0) == 0 ) {
            writeGeneratedSets(out);
            continue;
        }

        if ( !isConverterDirective(t) ) {
            out << line << "\n";
        }
    }
}

void Grid::prepareBCSets()
{
    generatedNodeSets.clear();

    int setID = 1;

    for (size_t i = 0; i < bcRequests.size(); ++i) {
        std::set < int > ns = collectBCNodes(bcRequests [ i ]);
        if ( ns.empty() ) {
            continue;
        }

        SetDef sd;
        sd.setID = setID++;
        sd.nodeIDs.assign(ns.begin(), ns.end() );

        generatedNodeSets.push_back(sd);

        bcRequests [ i ].setID = sd.setID;
    }
}

void Grid::prepareLiveLoadSets()
{
    const size_t n = nodes.size();

    loadFx.assign(n, 0.0);
    loadFy.assign(n, 0.0);
    loadFz.assign(n, 0.0);
    loadNodeSetID.assign(n, -1);
    loadNodeLtf.assign(n, 1);

    // --- accumulate forces ---
    for (const auto &req : loadRequests) {
        std::vector < double > w(n, 0.0);

        if ( req.entType == 1 ) {
            for (size_t i = 0; i < n; ++i) {
                if ( nodes [ i ].entType == 1 && nodes [ i ].entID == req.entID ) {
                    w [ i ] = 1.0;
                }
            }
        } else if ( req.entType == 2 ) {
            computeNodalLengthsOnCurve(req.entID, w);
        } else {
            computeNodalAreasOnTriEntity(req.entType, req.entID, w);
        }

        double sumW = 0.0;
        int nLoaded = 0;
        for (size_t i = 0; i < n; ++i) {
            sumW += w [ i ];
            if ( w [ i ] > 0.0 ) {
                ++nLoaded;
            }
        }

        for (size_t i = 0; i < n; ++i) {
            if ( w [ i ] <= 0.0 ) {
                continue;
            }

            double Fi = req.q * w [ i ];

            loadFx [ i ] += Fi * liveDir.at(1);
            loadFy [ i ] += Fi * liveDir.at(2);
            loadFz [ i ] += Fi * liveDir.at(3);
            // Per-node LTF: last #@LOAD touching this node wins. Mixing
            // different LTFs into one NodalLoad isn't representable, so
            // separate loads with different LTFs should target disjoint nodes.
            loadNodeLtf [ i ] = req.ltf;
        }
    }

    // --- create sets ---
    int nextSetID = 1;
    for (const auto &sd : generatedNodeSets) {
        if ( sd.setID >= nextSetID ) {
            nextSetID = sd.setID + 1;
        }
    }

    for (size_t i = 0; i < n; ++i) {
        const double tol = 1e-15;
        if ( std::abs(loadFx [ i ]) < tol &&
             std::abs(loadFy [ i ]) < tol &&
             std::abs(loadFz [ i ]) < tol ) {
            continue;
        }

        SetDef sd;
        sd.setID = nextSetID++;
        sd.nodeIDs.push_back(nodes [ i ].id);

        generatedNodeSets.push_back(sd);

        loadNodeSetID [ i ] = sd.setID;
    }
}


void Grid::writeT3dNodesOofem(std::ostream &out)
{
    for (const auto &n : nodes) {
        out << "node " << n.id
            << " coords 3 "
            << std::scientific
            << n.x << " " << n.y << " " << n.z
            << "\n";
    }
}

void Grid::writeT3dElemsOofem(std::ostream &out, int &eid)
{
    const bool is3D = !tets.empty();
    const bool useFrame = use3DFrameSection;

    for (size_t i = 0; i < edges.size(); ++i) {
        const Edge &e = edges [ i ];

        // =================================================
        // 3D tetrahedral case: barycentric polygon section
        // =================================================

        if ( is3D ) {
            if ( useFrame ) {
                const EdgeSpec spec = resolveEdgeSpec(e, EdgeSpec{ "lattice3d", 1, 1 });
                out << spec.elementName << " " << eid++
                    << " nodes 2 " << e.n1 << " " << e.n2
                    << " crossSect " << spec.crossSect
                    << " mat " << spec.material
                    << "\n";
                continue;
            }

            oofem::FloatArray polycoords;
            buildEdgePolygon3D( ( int ) i, polycoords);

            // edge endpoints
            oofem::FloatArray xi = getX(e.n1);
            oofem::FloatArray xj = getX(e.n2);

            // midpoint
            oofem::FloatArray xm(3);
            xm = xi;
            xm.add(xj);
            xm.times(0.5);

            // edge direction
            oofem::FloatArray u(3);
            u.beDifferenceOf(xj, xi);
            double L = u.computeNorm();
            if ( L <= 0.0 ) {
                converter::error("Zero edge length in writeT3dElemsOofem");
            }
            u.times(1.0 / L);

            // local transverse basis r,s
            oofem::FloatArray ref(3), r(3), s(3);
            ref.zero();
            ref.at(3) = 1.0;

            if ( fabs(u.dotProduct(ref) ) > 0.9 ) {
                ref.zero();
                ref.at(2) = 1.0;
            }

            r.beVectorProductOf(ref, u);
            r.normalize();

            s.beVectorProductOf(u, r);
            s.normalize();

            // area of current polygon
            double A_geom = computePolygonAreaProjected(polycoords, xm, r, s);
            if ( A_geom <= 0.0 ) {
                converter::errorf("Zero or negative geometric area for edge %zu (%d, %d): A_geom = %g",
                                  i, e.n1, e.n2, A_geom);
            }

            // target area based on V/(3*l)
            double A_target = computeTargetArea( ( int ) i, L);
            if ( A_target <= 0.0 ) {
                converter::errorf("Zero or negative target area for edge %zu (%d, %d): A_target = %g",
                                  i, e.n1, e.n2, A_target);
            }

            double scale = sqrt(A_target / A_geom);

            // scale polygon uniformly about midpoint
            int npts = polycoords.giveSize() / 3;
            for (int k = 0; k < npts; ++k) {
                oofem::FloatArray p(3), d(3);

                p.at(1) = polycoords.at(3 * k + 1);
                p.at(2) = polycoords.at(3 * k + 2);
                p.at(3) = polycoords.at(3 * k + 3);

                d.beDifferenceOf(p, xm);
                d.times(scale);

                p = xm;
                p.add(d);

                polycoords.at(3 * k + 1) = p.at(1);
                polycoords.at(3 * k + 2) = p.at(2);
                polycoords.at(3 * k + 3) = p.at(3);
            }

            // write 3D element
            const EdgeSpec spec = resolveEdgeSpec(e, EdgeSpec{ "lattice3D", 1, 1 });
            out << spec.elementName << " " << eid++
                << " nodes 2 " << e.n1 << " " << e.n2
                << " crossSect " << spec.crossSect
                << " mat " << spec.material
                << " polycoords " << polycoords.giveSize() << " "
                << std::scientific;

            for (int k = 1; k <= polycoords.giveSize(); ++k) {
                out << polycoords.at(k);
                if ( k < polycoords.giveSize() ) {
                    out << " ";
                }
            }
            out << "\n";

            continue;
        }

        // ===========
        // Shell case:
        // ===========

        if ( useFrame ) {
            const EdgeSpec spec = resolveEdgeSpec(e, EdgeSpec{ "lattice3d", 1, 1 });
            out << spec.elementName << " " << eid++
                << " nodes 2 " << e.n1 << " " << e.n2
                << " crossSect " << spec.crossSect
                << " mat " << spec.material
                << "\n";
            continue;
        }

        // thickness from adjacent triangle(s)
        double t = 0.0;

        if ( e.tri1 >= 0 && e.tri2 >= 0 ) {
            const Tri &tr1 = tris [ e.tri1 ];
            const Tri &tr2 = tris [ e.tri2 ];

            double t1 = giveThicknessForEntity(tr1.entType, tr1.entID);
            double t2 = giveThicknessForEntity(tr2.entType, tr2.entID);

            t = 0.5 * ( t1 + t2 );
        } else if ( e.tri1 >= 0 ) {
            const Tri &tr1 = tris [ e.tri1 ];
            t = giveThicknessForEntity(tr1.entType, tr1.entID);
        } else if ( e.tri2 >= 0 ) {
            const Tri &tr2 = tris [ e.tri2 ];
            t = giveThicknessForEntity(tr2.entType, tr2.entID);
        } else {
            converter::error("Edge has no adjacent triangle; cannot determine shell thickness");
        }

        const double b = 0.5 * t;

        // endpoints
        oofem::FloatArray xi = getX(e.n1);
        oofem::FloatArray xj = getX(e.n2);

        // axis direction
        oofem::FloatArray u(3);
        u.beDifferenceOf(xj, xi);
        u.normalize();

        // midpoint
        oofem::FloatArray xm = xi;
        xm.add(xj);
        xm.times(0.5);

        // averaged normal
        oofem::FloatArray n = triNormal(e.tri1);

        if ( e.tri2 >= 0 ) {
            oofem::FloatArray n2 = triNormal(e.tri2);
            n.add(n2);
            n.normalize();
        }

        // width direction
        oofem::FloatArray r(3);
        r.beVectorProductOf(n, u);
        r.normalize();

        // --- projected side distances from barycentres ---
        double aPlus  = 0.0;
        double aMinus = 0.0;

        if ( e.tri1 >= 0 ) {
            oofem::FloatArray bc1 = triBarycentre(e.tri1);
            oofem::FloatArray d1(3);
            d1.beDifferenceOf(bc1, xm);

            double s1 = d1.dotProduct(r);

            if ( s1 >= 0.0 ) {
                aPlus = std::max(aPlus, s1);
            } else {
                aMinus = std::max(aMinus, -s1);
            }
        }

        if ( e.tri2 >= 0 ) {
            oofem::FloatArray bc2 = triBarycentre(e.tri2);
            oofem::FloatArray d2(3);
            d2.beDifferenceOf(bc2, xm);

            double s2 = d2.dotProduct(r);

            if ( s2 >= 0.0 ) {
                aPlus = std::max(aPlus, s2);
            } else {
                aMinus = std::max(aMinus, -s2);
            }
        }

        // fallback safety
        if ( aPlus <= 0.0 && aMinus <= 0.0 ) {
            converter::error("Both projected side widths are zero in writeT3dElemsOofem");
        }

        double wGeom = aPlus + aMinus;
        if ( wGeom <= 0.0 ) {
            converter::error("Geometric width is zero in writeT3dElemsOofem");
        }


        double s = 1.0;

        if ( shellWidthScale > 0.0 ) {
            s = shellWidthScale;
        } else {
            double Le = edgeLength(e);
            double wTarget = 0.0;

            if ( e.tri1 >= 0 ) {
                wTarget += 2.0 * triArea(e.tri1) / ( 3.0 * Le );
            }
            if ( e.tri2 >= 0 ) {
                wTarget += 2.0 * triArea(e.tri2) / ( 3.0 * Le );
            }

            s = wTarget / wGeom;
        }

        aPlus  *= s;
        aMinus *= s;

        // compute 4 corners
        oofem::FloatArray x1(3), x2(3), x3(3), x4(3), tmp(3);
        x1 = xm;
        x2 = xm;
        x3 = xm;
        x4 = xm;

        // x1 = xm + aPlus*r + b*n
        tmp = r;
        tmp.times(+aPlus);
        x1.add(tmp);
        tmp = n;
        tmp.times(+b);
        x1.add(tmp);

        // x2 = xm - aMinus*r + b*n
        tmp = r;
        tmp.times(-aMinus);
        x2.add(tmp);
        tmp = n;
        tmp.times(+b);
        x2.add(tmp);

        // x3 = xm - aMinus*r - b*n
        tmp = r;
        tmp.times(-aMinus);
        x3.add(tmp);
        tmp = n;
        tmp.times(-b);
        x3.add(tmp);

        // x4 = xm + aPlus*r - b*n
        tmp = r;
        tmp.times(+aPlus);
        x4.add(tmp);
        tmp = n;
        tmp.times(-b);
        x4.add(tmp);

        // write shell element
        const EdgeSpec spec = resolveEdgeSpec(e, EdgeSpec{ "lattice3Dnl", 1, 1 });
        out << spec.elementName << " " << eid++
            << " nodes 2 " << e.n1 << " " << e.n2
            << " crossSect " << spec.crossSect
            << " mat " << spec.material
            << " shellnormal 3 "
            << std::scientific
            << n.at(1) << " " << n.at(2) << " " << n.at(3)
            << " polycoords 12 "
            << x1.at(1) << " " << x1.at(2) << " " << x1.at(3) << " "
            << x2.at(1) << " " << x2.at(2) << " " << x2.at(3) << " "
            << x3.at(1) << " " << x3.at(2) << " " << x3.at(3) << " "
            << x4.at(1) << " " << x4.at(2) << " " << x4.at(3)
            << "\n";
    }
}

void Grid::computeRebarCounts(int &nRebarSegs, int &nRebarLinks) const
{
    nRebarSegs  = 0;
    nRebarLinks = 0;
    if ( rebarSpecs.empty() ) {
        return;
    }

    std::set < int > rebarCurveIds;
    for (const auto &r : rebarSpecs) {
        rebarCurveIds.insert(r.curveID);
    }

    // Every node appearing in a rebar segment (endpoint vertex or interior)
    // gets a latticelink3D to the nearest matrix node. The user is expected
    // to declare rebar curves with independent vertices so no rebar node
    // physically coincides with a matrix node.
    std::set < int > linkNodes;
    for (const auto &e : lin1ds) {
        if ( !rebarCurveIds.count(e.entID) ) {
            continue;
        }
        ++nRebarSegs;
        linkNodes.insert(e.n1);
        linkNodes.insert(e.n2);
    }
    nRebarLinks = ( int ) linkNodes.size();
}


void Grid::writeT3dRebarOofem(std::ostream &out, int &eid)
{
    if ( rebarSpecs.empty() ) {
        return;
    }

    // Map: curveID -> RebarSpec (last one wins on duplicate declarations).
    std::map < int, RebarSpec > specByCurve;
    for (const auto &r : rebarSpecs) {
        specByCurve [ r.curveID ] = r;
    }

    // Per-node bookkeeping: list of (segment index, "this node is n1") pairs,
    // so we can compute tributary length and an averaged tangent at each rebar
    // node. The rebar curve ID is also stored to look up the spec.
    struct NodeUse {
        int segIdx;
        bool isFirst;            // true if this node is segment's n1
    };
    std::map < int, std::vector< NodeUse > > nodeUses;
    std::map < int, int > nodeCurve;          // rebar node id -> rebar curve id

    // First pass: emit one lattice3D per rebar segment, build nodeUses.
    for (size_t si = 0; si < lin1ds.size(); ++si) {
        const Lin1d &e = lin1ds [ si ];
        auto it = specByCurve.find(e.entID);
        if ( it == specByCurve.end() ) {
            continue;
        }
        const RebarSpec &r = it->second;

        out << r.element << " " << eid++
            << " nodes 2 " << e.n1 << " " << e.n2
            << " crossSect " << r.crossSect
            << " mat " << r.material
            << "\n";

        nodeUses [ e.n1 ].push_back({ ( int ) si, true });
        nodeUses [ e.n2 ].push_back({ ( int ) si, false });
        nodeCurve [ e.n1 ] = e.entID;
        nodeCurve [ e.n2 ] = e.entID;
    }

    if ( nodeUses.empty() ) {
        // No rebar segments actually present (e.g. curve was declared but
        // never meshed with `output yes`). Silently skip the link pass.
        return;
    }

    // Set of all node ids that lie on any rebar curve. Excluded from the
    // candidate matrix-node pool so the nearest-vertex query cannot pick a
    // rebar node back. The user is expected to declare rebar curves with
    // independent vertices so no rebar node physically coincides with a
    // matrix node.
    std::set < int > rebarNodeIds;
    for (const auto &nu : nodeUses) {
        rebarNodeIds.insert(nu.first);
    }

    // Second pass: one latticelink3D per rebar node, linking to the nearest
    // non-rebar (matrix) node.
    for (const auto &nu : nodeUses) {
        const int rebarNodeId = nu.first;
        const auto &uses = nu.second;
        const RebarSpec &r = specByCurve.at(nodeCurve.at(rebarNodeId) );

        const oofem::FloatArray xR = getX(rebarNodeId);

        // Tributary length: half the length of each adjacent rebar segment.
        // Interior node (uses.size()==2): L = (L1 + L2)/2.
        // End node      (uses.size()==1): L = L1/2.
        double length = 0.;
        for (const NodeUse &u : uses) {
            const Lin1d &seg = lin1ds [ u.segIdx ];
            const oofem::FloatArray xA = getX(seg.n1);
            const oofem::FloatArray xB = getX(seg.n2);
            oofem::FloatArray d(3);
            d.beDifferenceOf(xB, xA);
            length += 0.5 * d.computeNorm();
        }

        // Tangent: take the first adjacent segment's direction (n1 -> n2).
        // For straight rebars all adjacent segments share the same
        // direction, so the choice is exact; for curved rebars this is a
        // local approximation good enough for bond-slip integration.
        oofem::FloatArray tangent(3);
        tangent.zero();
        {
            const Lin1d &seg = lin1ds [ uses.front().segIdx ];
            const oofem::FloatArray xA = getX(seg.n1);
            const oofem::FloatArray xB = getX(seg.n2);
            tangent.beDifferenceOf(xB, xA);
            const double tnorm = tangent.computeNorm();
            if ( tnorm > 0. ) {
                tangent.times(1. / tnorm);
            }
        }

        // Nearest non-rebar node by Euclidean distance. Brute force is
        // O(N_matrix * N_rebar); fine for the McNeice-scale meshes targeted
        // here. Replace with an octree query if it becomes a hotspot.
        int    bestMatrixId = -1;
        double bestDist     = std::numeric_limits< double >::infinity();
        for (const Node &n : nodes) {
            if ( rebarNodeIds.count(n.id) ) {
                continue;
            }
            const double dx = n.x - xR.at(1);
            const double dy = n.y - xR.at(2);
            const double dz = n.z - xR.at(3);
            const double d2 = dx * dx + dy * dy + dz * dz;
            if ( d2 < bestDist ) {
                bestDist     = d2;
                bestMatrixId = n.id;
            }
        }
        if ( bestMatrixId < 0 ) {
            converter::errorf("#@rebar: no matrix node found for rebar node %d "
                              "(curve %d) — mesh has no non-rebar nodes",
                              rebarNodeId, r.curveID);
        }

        out << "latticelink3D " << eid++
            << " nodes 2 " << bestMatrixId << " " << rebarNodeId
            << " crossSect " << r.bondCS
            << " mat " << r.bondMat
            << " length " << std::scientific << length
            << " diameter " << r.diameter
            << " dirvector 3 " << tangent.at(1) << " " << tangent.at(2) << " " << tangent.at(3)
            << "\n";
    }
}


std::pair< int, int >
Grid::entityForEdge(const Edge &e) const
{
    auto idxA = nodeIndex.find(e.n1);
    auto idxB = nodeIndex.find(e.n2);
    if ( idxA != nodeIndex.end() && idxB != nodeIndex.end() ) {
        const Node &na = nodes [ idxA->second ];
        const Node &nb = nodes [ idxB->second ];
        // Both endpoints classified to the same low-dim entity (curve/vertex).
        // Lowest entType wins by virtue of T3D's own classification.
        if ( na.entType > 0 && na.entType == nb.entType && na.entID == nb.entID ) {
            return { na.entType, na.entID };
        }
    }

    // Adjacent triangles (shell case) — surface entity.
    if ( e.tri1 >= 0 ) {
        const Tri &t1 = tris [ e.tri1 ];
        if ( e.tri2 >= 0 ) {
            const Tri &t2 = tris [ e.tri2 ];
            if ( t1.entType == t2.entType && t1.entID == t2.entID ) {
                return { t1.entType, t1.entID };
            }
        }
        return { t1.entType, t1.entID };          // boundary edge of this surface
    }

    // Adjacent tetrahedra (3D case) — region entity.
    if ( e.tet1 >= 0 && ( int ) tets.size() > e.tet1 ) {
        const Tet &t1 = tets [ e.tet1 ];
        if ( e.tet2 >= 0 ) {
            const Tet &t2 = tets [ e.tet2 ];
            if ( t1.entType == t2.entType && t1.entID == t2.entID ) {
                return { t1.entType, t1.entID };
            }
        }
        return { t1.entType, t1.entID };
    }

    return { 0, 0 };
}


Grid::EdgeSpec
Grid::resolveEdgeSpec(const Edge &e, const EdgeSpec &defaultSpec) const
{
    auto key = entityForEdge(e);
    auto it  = elementSpecsByEntity.find(key);
    if ( it != elementSpecsByEntity.end() ) {
        return it->second;
    }
    return defaultSpec;
}


void
Grid::resolveControlVertices()
{
    if ( controlVertexDefinitions.empty() ) return;
    const double tol = 0.1 * diameter;          // loose — user-declared point must land on the nearest mesh node
    oofem::FloatArray c;
    for ( const auto &def : controlVertexDefinitions ) {
        const int id = def.first;
        const oofem::FloatArray &target = def.second;
        int bestIdx = -1;
        double bestD2 = tol * tol;
        for ( int i = 1; i <= giveNumberOfDelaunayVertices(); i++ ) {
            giveDelaunayVertex(i)->giveCoordinates(c);
            double d2 = 0.;
            for ( int k = 1; k <= 3; k++ ) {
                double dd = c.at(k) - target.at(k);
                d2 += dd * dd;
            }
            if ( d2 < bestD2 ) {
                bestD2  = d2;
                bestIdx = i;
            }
        }
        if ( bestIdx <= 0 ) {
            converter::errorf("No Delaunay vertex within tol of #@controlvertex %d at (%g, %g, %g)",
                              id, target.at(1), target.at(2), target.at(3));
        }
        controlNodeIds[ id ] = bestIdx;
    }
}


int
Grid::resolveNotchMaterial(const oofem::FloatArray &A, const oofem::FloatArray &B,
                           int defaultMat) const
{
    if ( notchSpecs.empty() ) return defaultMat;
    const double mx = 0.5 * ( A.at(1) + B.at(1) );
    const double my = 0.5 * ( A.at(2) + B.at(2) );
    const double mz = 0.5 * ( A.at(3) + B.at(3) );
    for ( const auto &n : notchSpecs ) {
        if ( n.deleteFlag ) continue;
        if ( mx >= n.xmin && mx <= n.xmax &&
             my >= n.ymin && my <= n.ymax &&
             mz >= n.zmin && mz <= n.zmax ) {
            return n.material;
        }
    }
    return defaultMat;
}


bool
Grid::wasVoronoiOriginallyInsideDeletingNotch(int id) const
{
    if ( id < 1 || id >= ( int ) voronoiOrigInsideDeletingNotch.size() ) return false;
    return voronoiOrigInsideDeletingNotch[ id ] != 0;
}


bool
Grid::notchDeletes(const oofem::FloatArray &A, const oofem::FloatArray &B) const
{
    if ( notchSpecs.empty() ) return false;
    const double mx = 0.5 * ( A.at(1) + B.at(1) );
    const double my = 0.5 * ( A.at(2) + B.at(2) );
    const double mz = 0.5 * ( A.at(3) + B.at(3) );
    for ( const auto &n : notchSpecs ) {
        if ( !n.deleteFlag ) continue;
        if ( mx >= n.xmin && mx <= n.xmax &&
             my >= n.ymin && my <= n.ymax &&
             mz >= n.zmin && mz <= n.zmax ) {
            return true;
        }
    }
    return false;
}


bool
Grid::isInsideDeleteHole(double x, double y) const
{
    for ( const auto *h : holeList ) {
        if ( h != nullptr && h->isStrictlyInside(x, y) ) {
            return true;
        }
    }
    return false;
}


bool
Grid::onDeleteHoleRim(double x, double y, double tol) const
{
    for ( const auto *h : holeList ) {
        if ( h != nullptr && h->onRim(x, y, tol) ) {
            return true;
        }
    }
    return false;
}


void
Grid::project2DVoronoiVerticesToHoles()
{
    // Each hole owns its cross-section projection (cf. the per-region
    // Disk::modifyVoronoiCrossSection); the grid just drives the list.
    const double tol = this->giveTol();
    for ( auto *h : holeList ) {
        if ( h != nullptr ) {
            h->projectVoronoiCrossSection(this, tol);
        }
    }
}

int
Grid::resolveInclusionMaterial(const oofem::FloatArray &A, const oofem::FloatArray &B,
                               int defaultMat) const
{
    for ( const auto &s : sphereInclusionSpecs ) {
        const double effR = s.radius + 0.5 * s.itz;
        const double d1 = std::sqrt(( A.at(1) - s.cx ) * ( A.at(1) - s.cx ) +
                                    ( A.at(2) - s.cy ) * ( A.at(2) - s.cy ) +
                                    ( A.at(3) - s.cz ) * ( A.at(3) - s.cz ) );
        const double d2 = std::sqrt(( B.at(1) - s.cx ) * ( B.at(1) - s.cx ) +
                                    ( B.at(2) - s.cy ) * ( B.at(2) - s.cy ) +
                                    ( B.at(3) - s.cz ) * ( B.at(3) - s.cz ) );
        const bool in1 = d1 < effR;
        const bool in2 = d2 < effR;
        if ( in1 && in2 ) {
            return s.inside;
        } else if ( in1 != in2 ) {
            return s.interface_;
        }
    }
    for ( const auto &c : cylinderInclusionSpecs ) {
        const double effR = c.radius + 0.5 * c.itz;
        const double ax = c.x2 - c.x1, ay = c.y2 - c.y1, az = c.z2 - c.z1;
        const double aLen2 = ax * ax + ay * ay + az * az;
        if ( aLen2 <= 0. ) continue;
        auto perp = [ & ](const oofem::FloatArray &P) {
            const double dx = P.at(1) - c.x1, dy = P.at(2) - c.y1, dz = P.at(3) - c.z1;
            const double cx = dy * az - dz * ay;
            const double cy = dz * ax - dx * az;
            const double cz = dx * ay - dy * ax;
            return std::sqrt(( cx * cx + cy * cy + cz * cz ) / aLen2);
        };
        const bool in1 = perp(A) < effR;
        const bool in2 = perp(B) < effR;
        if ( in1 && in2 ) {
            return c.inside;
        } else if ( in1 != in2 ) {
            if ( c.hasDebond ) {
                // Axial position of the edge midpoint: arclength from point 1
                // along the (unit) axis direction.
                const double mx = 0.5 * ( A.at(1) + B.at(1) ) - c.x1;
                const double my = 0.5 * ( A.at(2) + B.at(2) ) - c.y1;
                const double mz = 0.5 * ( A.at(3) + B.at(3) ) - c.z1;
                const double invLen = 1. / std::sqrt(aLen2);
                const double s = ( mx * ax + my * ay + mz * az ) * invLen;
                if ( s >= c.debondStart && s <= c.debondEnd ) {
                    return c.debondInterface;
                }
            }
            return c.interface_;
        }
    }
    return defaultMat;
}


bool
Grid::pointInsideAnyInclusion(const oofem::FloatArray &P) const
{
    for ( const auto &s : sphereInclusionSpecs ) {
        const double effR = s.radius + 0.5 * s.itz;
        const double dx = P.at(1) - s.cx, dy = P.at(2) - s.cy, dz = P.at(3) - s.cz;
        if ( std::sqrt(dx * dx + dy * dy + dz * dz) < effR ) return true;
    }
    for ( const auto &c : cylinderInclusionSpecs ) {
        const double effR = c.radius + 0.5 * c.itz;
        const double ax = c.x2 - c.x1, ay = c.y2 - c.y1, az = c.z2 - c.z1;
        const double aLen2 = ax * ax + ay * ay + az * az;
        if ( aLen2 <= 0. ) continue;
        const double dx = P.at(1) - c.x1, dy = P.at(2) - c.y1, dz = P.at(3) - c.z1;
        const double cx = dy * az - dz * ay;
        const double cy = dz * ax - dx * az;
        const double cz = dx * ay - dy * ax;
        if ( std::sqrt(( cx * cx + cy * cy + cz * cz ) / aLen2) < effR ) return true;
    }
    return false;
}


void Grid::writeBCRecords(std::ostream &out, int &bcID) const
{
    for (const auto &bc : bcRequests) {
        if ( bc.setID < 0 ) {
            continue;
        }

        out << "BoundaryCondition " << bcID++
            << " loadTimeFunction " << bc.ltf
            << " dofs " << bc.dofs.size();
        for (int d : bc.dofs) {
            out << " " << d;
        }

        out << " values " << bc.values.size();
        for (double v : bc.values) {
            out << " " << std::scientific << v;
        }

        out << " set " << bc.setID << "\n";
    }
}


void Grid::writeGeneratedSets(std::ostream &out) const
{
    for (const auto &sd : generatedNodeSets) {
        out << "set " << sd.setID
            << " nodes " << sd.nodeIDs.size();

        for (int nid : sd.nodeIDs) {
            out << " " << nid;
        }

        out << "\n";
    }
}

void Grid::giveVtkOutput(const std::string &fileName)
{
    // Write Voronoi *cell* VTU only if not periodic in any dir
    if ( periodicityFlag.at(1) != 1 &&
         periodicityFlag.at(2) != 1 &&
         periodicityFlag.at(3) != 1 ) {
        const std::string filename1 = fileName + ".voronoicell.vtu";
        FILE *f1 = converter::fopen_or_die(filename1, "w");
        giveVoronoiCellVTKOutput(f1);
        std::fclose(f1);
    }

    // Delaunay elements
    const std::string filename2 = fileName + ".delaunayelement.vtu";
    FILE *f2 = converter::fopen_or_die(filename2, "w");
    giveDelaunayElementVTKOutput(f2);
    std::fclose(f2);

    // Voronoi elements
    const std::string filename3 = fileName + ".voronoielement.vtu";
    FILE *f3 = converter::fopen_or_die(filename3, "w");
    giveVoronoiElementVTKOutput(f3);
    std::fclose(f3);
}

std::vector< int >
Grid::give3DStructuralElementIds()
{
    // Must follow the emission order and conditions of the Delaunay lines in give3DSMOutput.
    const bool periodic = periodicityFlag.at(1) == 1 || periodicityFlag.at(2) == 1 || periodicityFlag.at(3) == 1;
    const int nLines = this->giveNumberOfDelaunayLines();
    std::vector< int >ids(nLines + 1, 0);
    oofem::IntArray ends;
    oofem::FloatArray A(3), B(3);
    int counter = 0;
    for ( int i = 1; i <= nLines; i++ ) {
        Line *line = this->giveDelaunayLine(i);
        const int flag = line->giveOutsideFlag();
        const bool emitInside = ( flag == 0 || flag == 3 ) && ( periodic || line->delaunayAreaCheck() == 1 );
        if ( !emitInside && !( periodic && flag == 2 ) ) {
            continue;
        }
        line->giveLocalVertices(ends);
        this->giveDelaunayVertex(ends.at(1))->giveCoordinates(A);
        this->giveDelaunayVertex(ends.at(2))->giveCoordinates(B);
        if ( !notchDeletes(A, B) ) {
            ids [ i ] = ++counter;
        }
    }
    // lines outside the specimen are represented by their periodic partner, if there is one
    std::vector< int >answer = ids;
    for ( int i = 1; i <= nLines; i++ ) {
        if ( this->giveDelaunayLine(i)->giveOutsideFlag() == 1 ) {
            const int partner = periodic ? this->giveDelaunayLine(i)->givePeriodicElement() : 0;
            answer [ i ] = ( partner >= 1 && partner <= nLines ) ? ids [ partner ] : 0;
        }
    }
    return answer;
}


std::vector< int >
Grid::give3DTransportElementIds()
{
    // Must follow the emission order and conditions of the Voronoi lines in give3DTMOutput.
    const bool periodic = periodicityFlag.at(1) == 1 || periodicityFlag.at(2) == 1 || periodicityFlag.at(3) == 1;
    const int nLines = this->giveNumberOfVoronoiLines();
    std::vector< int >ids(nLines + 1, 0);
    oofem::IntArray ends;
    int counter = 0;
    for ( int i = 1; i <= nLines; i++ ) {
        const int flag = this->giveVoronoiLine(i)->giveOutsideFlag();
        if ( flag != 0 && !( periodic && flag == 2 ) ) {
            continue;
        }
        this->giveVoronoiLine(i)->giveLocalVertices(ends);
        if ( !( wasVoronoiOriginallyInsideDeletingNotch(ends.at(1)) && wasVoronoiOriginallyInsideDeletingNotch(ends.at(2)) ) ) {
            ids [ i ] = ++counter;
        }
    }
    std::vector< int >answer = ids;
    for ( int i = 1; i <= nLines; i++ ) {
        if ( this->giveVoronoiLine(i)->giveOutsideFlag() == 1 ) {
            const int partner = periodic ? this->giveVoronoiLine(i)->givePeriodicElement() : 0;
            answer [ i ] = ( partner >= 1 && partner <= nLines ) ? ids [ partner ] : 0;
        }
    }
    return answer;
}


void
Grid::give3DSMOutput(const std::string &fileName)
{
    // Unified SM writer: handles both non-periodic (plain 3DSM) and periodic
    // (formerly 3DFPZ) cases. Periodicity is driven by `perflag`. With at
    // least one periodic axis the writer emits the periodic control node,
    // pins the first inside Delaunay vertex, and uses lattice3Dboundary +
    // periodic-image node references for boundary-crossing lines.
    const bool periodic = ( periodicityFlag.at(1) == 1 ||
                            periodicityFlag.at(2) == 1 ||
                            periodicityFlag.at(3) == 1 );

    int numberOfNodes = 0;
    int numberOfLines = 0;
    oofem::FloatArray coords(3);
    oofem::IntArray lineNodes;
    oofem::IntArray crossSectionNodes;
    oofem::IntArray location(2);

    // Compact node maps: renumber inside / on-boundary Delaunay and
    // reinforcement vertices to consecutive ids so the emitted node list is
    // dense (OOFEM's MapBasedEntityRenumberingFunctor requires every
    // referenced id to be defined). Periodic-partner references returned by
    // Vertex::givePeriodicNode() are raw indices and must be remapped before
    // use.
    const int nDelV = this->giveNumberOfDelaunayVertices();
    std::vector< int >nodeMap(nDelV + 1, 0);
    int delauneyCounter = 0;
    for ( int i = 0; i < nDelV; i++ ) {
        int flag = this->giveDelaunayVertex(i + 1)->giveOutsideFlag();
        if ( flag == 0 || flag == 2 ) {
            nodeMap [ i + 1 ] = ++delauneyCounter;
        }
    }
    const int nDenseDelaunay = delauneyCounter;

    const int nReinf = this->giveNumberOfReinforcementNode();
    std::vector< int >reinfMap(nReinf + 1, 0);
    int reinfCounter = 0;
    for ( int i = 0; i < nReinf; i++ ) {
        int flag = this->giveReinforcementNode(i + 1)->giveOutsideFlag();
        if ( flag == 0 || flag == 2 ) {
            reinfMap [ i + 1 ] = nDenseDelaunay + ++reinfCounter;
        }
    }
    const int nDenseReinf = reinfCounter;

    auto mapId = [ & ](int rawId) {
        return nodeMap [ rawId ];
    };
    auto mapReinf = [ & ](int rawId) {
        return reinfMap [ rawId ];
    };

    // Endpoint resolution for periodic boundary fibre beams / links: replicate
    // the swap-to-partner the emit pass does and return the final dense id,
    // or 0 if no valid partner exists (orphan — element must be skipped).
    auto resolveReinfEndpoint = [ & ](int rawId) -> int {
        int f = this->giveReinforcementNode(rawId)->giveOutsideFlag();
        if ( f == 1 ) {
            int partner = this->giveReinforcementNode(rawId)->givePeriodicNode();
            if ( partner == 0 ) return 0;
            return reinfMap [ partner ];
        }
        return reinfMap [ rawId ];
    };
    auto resolveDelaunayEndpoint = [ & ](int rawId) -> int {
        int f = this->giveDelaunayVertex(rawId)->giveOutsideFlag();
        if ( f == 1 ) {
            int partner = this->giveDelaunayVertex(rawId)->givePeriodicNode();
            if ( partner == 0 ) return 0;
            return nodeMap [ partner ];
        }
        return nodeMap [ rawId ];
    };

    numberOfNodes = nDenseDelaunay + nDenseReinf;

    for ( int i = 0; i < this->giveNumberOfDelaunayLines(); i++ ) {
        int flag = this->giveDelaunayLine(i + 1)->giveOutsideFlag();
        bool emit;
        if ( periodic ) {
            emit = ( flag == 0 || flag == 2 || flag == 3 );
        } else {
            emit = ( flag == 0 || flag == 3 ) && this->giveDelaunayLine(i + 1)->delaunayAreaCheck() == 1;
        }
        if ( !emit ) continue;
        if ( !notchSpecs.empty() ) {
            oofem::IntArray endpoints;
            this->giveDelaunayLine(i + 1)->giveLocalVertices(endpoints);
            oofem::FloatArray cA(3), cB(3);
            this->giveDelaunayVertex(endpoints.at(1))->giveCoordinates(cA);
            this->giveDelaunayVertex(endpoints.at(2))->giveCoordinates(cB);
            if ( notchDeletes(cA, cB) ) continue;
        }
        numberOfLines++;
    }

    // Fibre beam segments (lattice3D / lattice3Dboundary, circular cross-section).
    // Skip orphan boundary beams whose periodic partners don't exist.
    int skippedOrphanBeams = 0;
    for ( int i = 0; i < this->giveNumberOfLatticeBeams(); i++ ) {
        int flag = this->giveLatticeBeam(i + 1)->giveOutsideFlag();
        if ( flag == 0 ) {
            numberOfLines++;
        } else if ( periodic && flag == 2 ) {
            this->giveLatticeBeam(i + 1)->giveLocalVertices(lineNodes);
            if ( resolveReinfEndpoint(lineNodes.at(1)) != 0 &&
                 resolveReinfEndpoint(lineNodes.at(2)) != 0 ) {
                numberOfLines++;
            } else {
                skippedOrphanBeams++;
            }
        }
    }

    // Fibre/matrix coupling links (latticelink3D / latticelink3Dboundary).
    // Endpoint 1 is reinforcement, endpoint 2 is Delaunay.
    int skippedOrphanLinks = 0;
    for ( int i = 0; i < this->giveNumberOfLatticeLinks(); i++ ) {
        int flag = this->giveLatticeLink(i + 1)->giveOutsideFlag();
        if ( flag == 0 ) {
            numberOfLines++;
        } else if ( periodic && flag == 2 ) {
            this->giveLatticeLink(i + 1)->giveLocalVertices(lineNodes);
            if ( resolveReinfEndpoint(lineNodes.at(1)) != 0 &&
                 resolveDelaunayEndpoint(lineNodes.at(2)) != 0 ) {
                numberOfLines++;
            } else {
                skippedOrphanLinks++;
            }
        }
    }
    if ( skippedOrphanBeams + skippedOrphanLinks > 0 ) {
        printf("give3DSMOutput: skipped %d orphan fibre boundary element(s) (%d beams, %d links) with no valid periodic partner\n",
               skippedOrphanBeams + skippedOrphanLinks, skippedOrphanBeams, skippedOrphanLinks);
    }

    // Periodic control-node id (only meaningful when periodic). Sits after
    // the dense Delaunay + reinforcement blocks.
    const int ctlNode = nDenseDelaunay + nDenseReinf + 1;
    const std::string ctlPlaceholder = "#@CTLNODE";

    // #@CTL<id> → resolved Delaunay-vertex id from #@controlvertex definitions.
    // Replace longer ids first so e.g. `#@CTL12` isn't consumed by the `#@CTL1` rule.
    std::vector< std::pair< std::string, int > >sortedCtlTokens;
    sortedCtlTokens.reserve(controlNodeIds.size());
    for ( const auto &kv : controlNodeIds ) {
        // Translate raw Delaunay index through the compact nodeMap in non-periodic mode;
        // periodic mode uses raw ids so mapId is identity there.
        sortedCtlTokens.emplace_back("#@CTL" + std::to_string(kv.first), mapId(kv.second));
    }
    std::sort(sortedCtlTokens.begin(), sortedCtlTokens.end(),
              [](const auto &a, const auto &b) { return a.first.size() > b.first.size(); });

    auto replaceAll = [](std::string &s, const std::string &needle, const std::string &replacement) {
        if ( needle.empty() ) return;
        size_t pos = 0;
        while ( ( pos = s.find(needle, pos) ) != std::string::npos ) {
            s.replace(pos, needle.size(), replacement);
            pos += replacement.size();
        }
    };

    auto substitute = [ & ](std::string &s) {
        // #@CTLNODE (periodic control node) — periodic mode only.
        if ( periodic ) {
            replaceAll(s, ctlPlaceholder, std::to_string(ctlNode));
        }
        // #@CTL<id> (mesh control vertices from #@controlvertex).
        for ( const auto &tok : sortedCtlTokens ) {
            replaceAll(s, tok.first, std::to_string(tok.second));
        }
    };

    // Specimen geometry for the control-node coordinates and (non-periodic) midpoint closure.
    oofem::FloatArray bounds;
    this->giveRegion(1)->defineBoundaries(bounds);
    oofem::FloatArray specimenDim(3);
    specimenDim.at(1) = bounds.at(2) - bounds.at(1);
    specimenDim.at(2) = bounds.at(4) - bounds.at(3);
    specimenDim.at(3) = bounds.at(6) - bounds.at(5);
    const double tol = this->giveTol();

    auto faceMask = [ & ](const oofem::FloatArray &c) {
        int m = 0;
        if ( std::abs(c.at(1) - bounds.at(1)) < tol ) m |= 1;
        if ( std::abs(c.at(1) - bounds.at(2)) < tol ) m |= 2;
        if ( std::abs(c.at(2) - bounds.at(3)) < tol ) m |= 4;
        if ( std::abs(c.at(2) - bounds.at(4)) < tol ) m |= 8;
        if ( std::abs(c.at(3) - bounds.at(5)) < tol ) m |= 16;
        if ( std::abs(c.at(3) - bounds.at(6)) < tol ) m |= 32;
        return m;
    };

    std::ifstream ctrl(controlFileName);
    std::ofstream out(fileName);
    if ( !ctrl ) {
        converter::error("give3DSMOutput: Cannot open control file");
    }
    if ( !out ) {
        converter::error("give3DSMOutput: Cannot open output file");
    }

    std::string line;
    bool injected = false;

    while ( std::getline(ctrl, line) ) {
        std::string t = line;
        size_t pos = t.find_first_not_of(" \t");
        if ( pos != std::string::npos ) {
            t.erase(0, pos);
        } else {
            t.clear();
        }

        if ( !injected && t.rfind("ncrosssect", 0) == 0 ) {
            std::istringstream iss(t);
            std::string token;
            out << "ndofman " << ( numberOfNodes + ( periodic ? 1 : 0 ) )
                << " nelem " << numberOfLines << " ";
            while ( iss >> token ) {
                out << token << " ";
            }
            out << "\n";

            // Delaunay nodes (inside or on boundary). In periodic mode, the
            // first inside vertex is pinned. Vertices matching a #@rigidarm
            // face are emitted as rigidarmnode slaved to the master
            // controlvertex (except the master itself, which is kept as a
            // regular node).
            int firstFlag = 0;
            for ( int i = 0; i < nDelV; i++ ) {
                int flag = this->giveDelaunayVertex(i + 1)->giveOutsideFlag();
                if ( flag != 0 && flag != 2 ) continue;

                this->giveDelaunayVertex(i + 1)->giveCoordinates(coords);
                int nid = nodeMap [ i + 1 ];

                // Check whether this vertex lands on any #@rigidarm face.
                const RigidArmSpec *raMatch = nullptr;
                for ( const auto &ra : rigidArmSpecs ) {
                    double faceCoord = ra.sideMax ? bounds.at(2 * ra.axis) : bounds.at(2 * ra.axis - 1);
                    if ( std::abs(coords.at(ra.axis) - faceCoord) >= tol ) continue;
                    auto it = controlNodeIds.find(ra.masterCtlId);
                    if ( it == controlNodeIds.end() ) continue;
                    int masterRaw = it->second;
                    if ( masterRaw == i + 1 ) continue;  // the master itself stays a regular node
                    raMatch = &ra;
                    break;
                }

                if ( raMatch ) {
                    auto it = controlNodeIds.find(raMatch->masterCtlId);
                    int masterNid = mapId(it->second);
                    out << "rigidarmnode " << nid << " coords 3 " << std::scientific
                        << coords.at(1) << " " << coords.at(2) << " " << coords.at(3)
                        << " master " << masterNid
                        << " mastermask 6";
                    for ( int k = 1; k <= 6; k++ ) out << " " << raMatch->mastermask.at(k);
                    out << " doftype 6";
                    for ( int k = 1; k <= 6; k++ ) out << " " << raMatch->doftype.at(k);
                    out << "\n";
                    continue;
                }

                // Check whether this vertex lands on any #@slaveside face.
                // Skip every named control vertex — they stay as regular masters
                // regardless of which face they sit on.
                bool isAnyControlVertex = false;
                for ( const auto &kv : controlNodeIds ) {
                    if ( kv.second == i + 1 ) { isAnyControlVertex = true; break; }
                }
                const SlaveSideSpec *ssMatch = nullptr;
                if ( !isAnyControlVertex ) {
                    for ( const auto &ss : slaveSideSpecs ) {
                        if ( ss.axis < 1 || ss.axis > 3 ) continue;
                        const double faceCoord = ss.sideMax ? bounds.at(2 * ss.axis)
                                                            : bounds.at(2 * ss.axis - 1);
                        if ( std::abs(coords.at(ss.axis) - faceCoord) >= tol ) continue;
                        if ( ss.inclusionOnly && !pointInsideAnyInclusion(coords) ) continue;
                        if ( controlNodeIds.find(ss.masterCtlId) == controlNodeIds.end() ) continue;
                        ssMatch = &ss;
                        break;
                    }
                }

                if ( ssMatch ) {
                    auto it = controlNodeIds.find(ssMatch->masterCtlId);
                    const int masterNid = mapId(it->second);
                    out << "node " << nid << " coords 3 " << std::scientific
                        << coords.at(1) << " " << coords.at(2) << " " << coords.at(3)
                        << " dofidmask 6 1 2 3 4 5 6 doftype 6";
                    for ( int k = 1; k <= 6; ++k ) {
                        out << " " << ( ssMatch->slavedDofs.contains(k) ? 1 : 0 );
                    }
                    out << " mastermask 6";
                    for ( int k = 1; k <= 6; ++k ) {
                        out << " " << ( ssMatch->slavedDofs.contains(k) ? masterNid : 0 );
                    }
                    out << "\n";
                    continue;
                }

                out << "node " << nid << " coords 3 " << std::scientific
                    << coords.at(1) << " " << coords.at(2) << " " << coords.at(3);
                bool wrotePeriodicPin = false;
                if ( periodic && firstFlag == 0 ) {
                    firstFlag = 1;
                    out << " bc 6 1 1 1 1 1 1";
                    wrotePeriodicPin = true;
                }
                if ( !wrotePeriodicPin && !nodeBCSpecs.empty() ) {
                    // Per-DOF bc array for 6-DOF lattice nodes: bcId is placed at
                    // each constrained DOF position (default translations 1 2 3),
                    // 0 elsewhere. Multiple matching specs (e.g. a corner) stack.
                    int bcPerDof[6] = { 0, 0, 0, 0, 0, 0 };
                    bool any = false;
                    for ( const auto &nb : nodeBCSpecs ) {
                        if ( nb.axis < 1 || nb.axis > 3 ) continue;
                        const double faceCoord = nb.sideMax ? bounds.at(2 * nb.axis)
                                                            : bounds.at(2 * nb.axis - 1);
                        if ( std::abs(coords.at(nb.axis) - faceCoord) >= tol ) continue;
                        if ( nb.matrixOnly && pointInsideAnyInclusion(coords) ) continue;
                        if ( nb.dofs.isEmpty() ) {
                            bcPerDof[0] = bcPerDof[1] = bcPerDof[2] = nb.bcId;
                        } else {
                            for ( int k = 1; k <= nb.dofs.giveSize(); ++k ) {
                                bcPerDof[ nb.dofs.at(k) - 1 ] = nb.bcId;
                            }
                        }
                        any = true;
                    }
                    if ( any ) {
                        out << " bc 6";
                        for ( int d = 0; d < 6; ++d ) out << " " << bcPerDof[d];
                    }
                }
                out << "\n";
            }

            // Reinforcement (fibre) nodes — dense ids sit after the Delaunay block.
            for ( int i = 0; i < nReinf; i++ ) {
                int flag = this->giveReinforcementNode(i + 1)->giveOutsideFlag();
                if ( flag != 0 && flag != 2 ) continue;
                this->giveReinforcementNode(i + 1)->giveCoordinates(coords);
                out << "node " << reinfMap [ i + 1 ] << " coords 3 " << std::scientific
                    << coords.at(1) << " " << coords.at(2) << " " << coords.at(3) << "\n";
            }

            // Periodic control node. Carries the six macroscopic-strain DOFs
            // {E_xx, E_yy, E_zz, G_yz, G_xz, G_xy} that lattice3Dboundary /
            // latticelink3Dboundary expect on their third (control) node.
            if ( periodic ) {
                out << "node " << ctlNode << " coords 3 " << std::scientific
                    << specimenDim.at(1) << " " << specimenDim.at(2) << " " << specimenDim.at(3)
                    << " dofidmask 6 31 32 33 40 41 42 load 1 2\n";
            }

            int elemCounter = 0;
            const std::vector< int >transportIds = emitCouplingFlag ? this->give3DTransportElementIds() : std::vector< int >();

            // Helper: starting from the default material 1, apply the
            // #@material_around overrides (element touches a named
            // controlvertex), then #@notch (midpoint inside a box), then
            // #@sphere/cylinderinclusion. Later stages can override earlier
            // ones.
            auto resolveLineMaterial = [ & ](int endpoint1, int endpoint2,
                                             const oofem::FloatArray &Acoord,
                                             const oofem::FloatArray &Bcoord) -> int {
                int mat = 1;
                for ( const auto &ma : materialAroundSpecs ) {
                    auto it = controlNodeIds.find(ma.ctlId);
                    if ( it == controlNodeIds.end() ) continue;
                    if ( endpoint1 == it->second || endpoint2 == it->second ) {
                        mat = ma.material;
                        break;
                    }
                }
                mat = resolveNotchMaterial(Acoord, Bcoord, mat);
                mat = resolveInclusionMaterial(Acoord, Bcoord, mat);
                return mat;
            };

            // Delaunay lines → lattice3D (inside) or lattice3Dboundary (periodic crossing).
            oofem::FloatArray A(3), B(3), M(3), cCurr(3), cNext(3);
            for ( int i = 0; i < this->giveNumberOfDelaunayLines(); i++ ) {
                int flag = this->giveDelaunayLine(i + 1)->giveOutsideFlag();

                const bool emitInside = ( flag == 0 || flag == 3 ) &&
                    ( periodic || this->giveDelaunayLine(i + 1)->delaunayAreaCheck() == 1 );
                const bool emitBoundary = periodic && flag == 2;
                if ( !emitInside && !emitBoundary ) continue;

                this->giveDelaunayLine(i + 1)->giveLocalVertices(lineNodes);
                this->giveDelaunayLine(i + 1)->giveCrossSectionVertices(crossSectionNodes);

                // Midpoint-based notch check uses the raw (pre-substitution) endpoints.
                oofem::FloatArray boundaryA(3), boundaryB(3);
                this->giveDelaunayVertex(lineNodes.at(1))->giveCoordinates(boundaryA);
                this->giveDelaunayVertex(lineNodes.at(2))->giveCoordinates(boundaryB);
                if ( notchDeletes(boundaryA, boundaryB) ) continue;
                int matBoundary = resolveLineMaterial(lineNodes.at(1), lineNodes.at(2),
                                                      boundaryA, boundaryB);
                auto boundaryBodyloadIt = bodyloadByMaterial.find(matBoundary);

                if ( emitBoundary ) {
                    location.zero();
                    for ( int m = 0; m < 2; m++ ) {
                        if ( this->giveDelaunayVertex(lineNodes.at(m + 1))->giveOutsideFlag() == 1 ) {
                            location.at(m + 1) = this->giveDelaunayVertex(lineNodes.at(m + 1))->giveLocation();
                            lineNodes.at(m + 1) = this->giveDelaunayVertex(lineNodes.at(m + 1))->givePeriodicNode();
                        }
                    }

                    out << "lattice3Dboundary " << ++elemCounter
                        << " nodes 3 " << mapId(lineNodes.at(1)) << " " << mapId(lineNodes.at(2)) << " " << ctlNode
                        << " crossSect " << matBoundary << " mat " << matBoundary
                        << " polycoords " << ( 3 * crossSectionNodes.giveSize() );
                    for ( int m = 0; m < crossSectionNodes.giveSize(); m++ ) {
                        this->giveVoronoiVertex(crossSectionNodes.at(m + 1))->giveCoordinates(coords);
                        out << " " << coords.at(1) << " " << coords.at(2) << " " << coords.at(3);
                    }
                    if ( emitCouplingFlag ) {
                        oofem::IntArray crossSectionElements;
                        this->giveDelaunayLine(i + 1)->giveCrossSectionElements(crossSectionElements);
                        out << " couplingflag 1 couplingnumber " << crossSectionElements.giveSize();
                        for ( int m = 0; m < crossSectionElements.giveSize(); m++ ) {
                            int vid = crossSectionElements.at(m + 1);
                            out << " " << transportIds.at(vid);
                        }
                    }
                    if ( boundaryBodyloadIt != bodyloadByMaterial.end() ) {
                        out << " bodyloads 1 " << boundaryBodyloadIt->second;
                    }
                    out << " location 2 " << location.at(1) << " " << location.at(2) << "\n";
                    continue;
                }

                // Inside element. In non-periodic mode, apply midpoint closure when
                // the cross-section polygon wraps around a specimen edge.
                this->giveDelaunayVertex(lineNodes.at(1))->giveCoordinates(A);
                this->giveDelaunayVertex(lineNodes.at(2))->giveCoordinates(B);
                M.at(1) = 0.5 * ( A.at(1) + B.at(1) );
                M.at(2) = 0.5 * ( A.at(2) + B.at(2) );
                M.at(3) = 0.5 * ( A.at(3) + B.at(3) );

                const int nPoly = crossSectionNodes.giveSize();
                std::vector< oofem::FloatArray >polyOut;
                polyOut.reserve(nPoly + 3);
                for ( int m = 0; m < nPoly; m++ ) {
                    this->giveVoronoiVertex(crossSectionNodes.at(m + 1))->giveCoordinates(cCurr);
                    polyOut.push_back(cCurr);

                    if ( !periodic ) {
                        int next = ( m + 1 ) % nPoly;
                        this->giveVoronoiVertex(crossSectionNodes.at(next + 1))->giveCoordinates(cNext);
                        int mCurr = faceMask(cCurr);
                        int mNext = faceMask(cNext);
                        if ( mCurr != 0 && mNext != 0 && ( mCurr & mNext ) == 0 ) {
                            polyOut.push_back(M);
                        }
                    }
                }

                int matInside = resolveLineMaterial(lineNodes.at(1), lineNodes.at(2), A, B);
                auto insideBodyloadIt = bodyloadByMaterial.find(matInside);
                auto insideElemNameIt = elementNameByMaterial.find(matInside);
                const std::string insideElemName =
                    ( insideElemNameIt != elementNameByMaterial.end() )
                    ? insideElemNameIt->second : std::string("lattice3D");
                out << insideElemName << " " << ++elemCounter
                    << " nodes 2 " << mapId(lineNodes.at(1)) << " " << mapId(lineNodes.at(2))
                    << " crossSect " << matInside << " mat " << matInside
                    << " polycoords " << 3 * ( int ) polyOut.size();
                for ( const auto &c : polyOut ) {
                    out << " " << c.at(1) << " " << c.at(2) << " " << c.at(3);
                }
                if ( emitCouplingFlag ) {
                    oofem::IntArray crossSectionElements;
                    this->giveDelaunayLine(i + 1)->giveCrossSectionElements(crossSectionElements);
                    out << " couplingflag 1 couplingnumber " << crossSectionElements.giveSize();
                    for ( int m = 0; m < crossSectionElements.giveSize(); m++ ) {
                        int vid = crossSectionElements.at(m + 1);
                        out << " " << transportIds.at(vid);
                    }
                }
                if ( insideBodyloadIt != bodyloadByMaterial.end() ) {
                    out << " bodyloads 1 " << insideBodyloadIt->second;
                }
                out << "\n";
            }

            // Fibre beam segments: lattice3D / lattice3Dboundary with circular
            // cross-section (defined by latticecs 2 in the control file).
            for ( int i = 0; i < this->giveNumberOfLatticeBeams(); i++ ) {
                int flag = this->giveLatticeBeam(i + 1)->giveOutsideFlag();
                const bool emitInside = ( flag == 0 );
                const bool emitBoundary = periodic && flag == 2;
                if ( !emitInside && !emitBoundary ) continue;

                this->giveLatticeBeam(i + 1)->giveLocalVertices(lineNodes);

                if ( emitBoundary ) {
                    location.zero();
                    for ( int m = 0; m < 2; m++ ) {
                        if ( this->giveReinforcementNode(lineNodes.at(m + 1))->giveOutsideFlag() == 1 ) {
                            location.at(m + 1) = this->giveReinforcementNode(lineNodes.at(m + 1))->giveLocation();
                            lineNodes.at(m + 1) = this->giveReinforcementNode(lineNodes.at(m + 1))->givePeriodicNode();
                        }
                    }
                    if ( lineNodes.at(1) == 0 || lineNodes.at(2) == 0 ||
                         mapReinf(lineNodes.at(1)) == 0 || mapReinf(lineNodes.at(2)) == 0 ) {
                        continue;
                    }
                    out << "lattice3Dboundary " << ++elemCounter
                        << " nodes 3 " << mapReinf(lineNodes.at(1)) << " " << mapReinf(lineNodes.at(2))
                        << " " << ctlNode << " crossSect 2 mat 2"
                        << " location 2 " << location.at(1) << " " << location.at(2) << "\n";
                } else {
                    out << "lattice3D " << ++elemCounter
                        << " nodes 2 " << mapReinf(lineNodes.at(1)) << " " << mapReinf(lineNodes.at(2))
                        << " crossSect 2 mat 2\n";
                }
            }

            // Fibre/matrix coupling links: latticelink3D / latticelink3Dboundary.
            // Endpoint 1 is a reinforcement node (offset by nDelV);
            // endpoint 2 is a matrix Delaunay vertex (raw id).
            for ( int i = 0; i < this->giveNumberOfLatticeLinks(); i++ ) {
                int flag = this->giveLatticeLink(i + 1)->giveOutsideFlag();
                const bool emitInside = ( flag == 0 );
                const bool emitBoundary = periodic && flag == 2;
                if ( !emitInside && !emitBoundary ) continue;

                this->giveLatticeLink(i + 1)->giveLocalVertices(lineNodes);
                const double linkLen = this->giveLatticeLink(i + 1)->giveAssociatedLength();
                const double linkDiam = this->giveLatticeLink(i + 1)->giveDiameter();
                const double linkLend = this->giveLatticeLink(i + 1)->giveEndLength();
                oofem::FloatArray linkDir = this->giveLatticeLink(i + 1)->giveDirectionVector();

                if ( emitBoundary ) {
                    location.zero();
                    if ( this->giveReinforcementNode(lineNodes.at(1))->giveOutsideFlag() == 1 ) {
                        location.at(1) = this->giveReinforcementNode(lineNodes.at(1))->giveLocation();
                        lineNodes.at(1) = this->giveReinforcementNode(lineNodes.at(1))->givePeriodicNode();
                    }
                    if ( this->giveDelaunayVertex(lineNodes.at(2))->giveOutsideFlag() == 1 ) {
                        location.at(2) = this->giveDelaunayVertex(lineNodes.at(2))->giveLocation();
                        lineNodes.at(2) = this->giveDelaunayVertex(lineNodes.at(2))->givePeriodicNode();
                    }
                    if ( lineNodes.at(1) == 0 || lineNodes.at(2) == 0 ||
                         mapReinf(lineNodes.at(1)) == 0 || mapId(lineNodes.at(2)) == 0 ) {
                        continue;
                    }
                    out << "latticelink3Dboundary " << ++elemCounter
                        << " nodes 3 " << mapId(lineNodes.at(2)) << " " << mapReinf(lineNodes.at(1))
                        << " " << ctlNode << " crossSect 3 mat 3"
                        << " length " << linkLen << " diameter " << linkDiam
                        << " dirvector 3 " << linkDir.at(1) << " " << linkDir.at(2) << " " << linkDir.at(3)
                        << " L_end " << linkLend
                        << " location 2 " << location.at(2) << " " << location.at(1) << "\n";
                } else {
                    out << "latticelink3D " << ++elemCounter
                        << " nodes 2 " << mapId(lineNodes.at(2)) << " " << mapReinf(lineNodes.at(1))
                        << " crossSect 3 mat 3"
                        << " length " << linkLen << " diameter " << linkDiam
                        << " dirvector 3 " << linkDir.at(1) << " " << linkDir.at(2) << " " << linkDir.at(3)
                        << " L_end " << linkLend << "\n";
                }
            }

            injected = true;
            continue;
        }

        if ( !isConverterDirective(t) ) {
            std::string written = line;
            substitute(written);
            out << written << "\n";
        }
    }
}


void
Grid::give3DTMOutput(const std::string &fileName)
{
    // Unified TM writer: handles both non-periodic (the original 3DTMQhull
    // case) and periodic cases. Mirrors give3DSMOutput's periodic structure.
    // In non-periodic mode compact Voronoi-vertex ids (1..N) are used; in
    // periodic mode raw ids are used because periodic-partner references
    // returned by Vertex::givePeriodicNode() are raw indices.
    const bool periodic = ( periodicityFlag.at(1) == 1 ||
                            periodicityFlag.at(2) == 1 ||
                            periodicityFlag.at(3) == 1 );

    oofem::FloatArray coords(3);
    oofem::IntArray nodes;
    oofem::IntArray crossSectionNodes;
    oofem::IntArray location(2);

    // Compact Voronoi-vertex id map for non-periodic mode (1..N over
    // flag==0 | flag==2 vertices). Periodic mode uses raw ids.
    const int nVorV = this->giveNumberOfVoronoiVertices();
    std::unordered_map< int, int >nodeIdMap;
    int numberOfNodes = 0;
    for ( int i = 0; i < nVorV; i++ ) {
        int flag = this->giveVoronoiVertex(i + 1)->giveOutsideFlag();
        if ( flag == 0 || flag == 2 ) {
            if ( !periodic ) {
                nodeIdMap [ i + 1 ] = ++numberOfNodes;
            } else {
                ++numberOfNodes;
            }
        }
    }
    auto mapId = [ & ](int rawId) {
        return periodic ? rawId : nodeIdMap.at(rawId);
    };

    int numberOfLines = 0;
    for ( int i = 0; i < this->giveNumberOfVoronoiLines(); i++ ) {
        int flag = this->giveVoronoiLine(i + 1)->giveOutsideFlag();
        const bool emit = ( flag == 0 ) || ( periodic && flag == 2 );
        if ( !emit ) continue;
        // Drop TM elements *entirely* inside a delete-mode notch — both
        // Voronoi endpoints were originally (pre-projection) inside the
        // notch box. Crossing edges (one inside, one outside) have already
        // had their inside endpoint snapped to the notch face by
        // `project3DVoronoiVerticesToNotches` and are kept.
        if ( !notchSpecs.empty() ) {
            oofem::IntArray endpoints;
            this->giveVoronoiLine(i + 1)->giveLocalVertices(endpoints);
            if ( wasVoronoiOriginallyInsideDeletingNotch(endpoints.at(1)) &&
                 wasVoronoiOriginallyInsideDeletingNotch(endpoints.at(2)) ) continue;
        }
        numberOfLines++;
    }

    // Periodic control node id: one past the last raw Voronoi vertex.
    const int ctlNode = nVorV + 1;
    const std::string ctlPlaceholder = "#@CTLNODE";

    auto replaceAll = [](std::string &s, const std::string &needle, const std::string &replacement) {
        if ( needle.empty() ) return;
        size_t pos = 0;
        while ( ( pos = s.find(needle, pos) ) != std::string::npos ) {
            s.replace(pos, needle.size(), replacement);
            pos += replacement.size();
        }
    };

    auto substitute = [ & ](std::string &s) {
        if ( periodic ) {
            replaceAll(s, ctlPlaceholder, std::to_string(ctlNode));
        }
    };

    std::ifstream ctrl(controlFileName);
    std::ofstream out(fileName);
    if ( !ctrl ) {
        converter::error("give3DTMOutput: Cannot open control file");
    }
    if ( !out ) {
        converter::error("give3DTMOutput: Cannot open output file");
    }

    // Bounds for #@nodebc face matching (region 1's bounding box). Tagging
    // is inlined in the node loop so it can merge with the periodic pin
    // (`bc 1 1`) into a single `bc <n> …` suffix.
    const double nbTol = this->giveTol();
    oofem::FloatArray nbBounds;
    this->giveRegion(1)->defineBoundaries(nbBounds);

    std::string line_s;
    bool injected = false;

    while ( std::getline(ctrl, line_s) ) {
        std::string t = line_s;
        size_t pos = t.find_first_not_of(" \t");
        if ( pos != std::string::npos ) {
            t.erase(0, pos);
        } else {
            t.clear();
        }

        if ( !injected && t.rfind("ncrosssect", 0) == 0 ) {
            std::istringstream iss(t);
            std::string token;
            out << "ndofman " << ( numberOfNodes + ( periodic ? 1 : 0 ) )
                << " nelem " << numberOfLines << " ";
            while ( iss >> token ) {
                out << token << " ";
            }
            out << "\n";

            // write Voronoi nodes. In periodic mode the first emitted vertex
            // is pinned (bc 1 1) to remove the transport rigid-body mode.
            // #@nodebc tags merge with the periodic pin into a combined
            // `bc <n> …` suffix on the first node.
            int firstFlag = 0;
            for ( int i = 0; i < nVorV; i++ ) {
                int flag = this->giveVoronoiVertex(i + 1)->giveOutsideFlag();
                if ( flag != 0 && flag != 2 ) continue;
                this->giveVoronoiVertex(i + 1)->giveCoordinates(coords);
                int nid = periodic ? ( i + 1 ) : nodeIdMap.at(i + 1);
                out << "node " << nid << " coords 3 " << std::scientific
                    << coords.at(1) << " " << coords.at(2) << " " << coords.at(3);
                std::vector< int > bcIds;
                if ( periodic && firstFlag == 0 ) {
                    firstFlag = 1;
                    bcIds.push_back(1);
                }
                for ( const auto &nb : nodeBCSpecs ) {
                    if ( nb.axis < 1 || nb.axis > 3 ) continue;
                    const double faceCoord = nb.sideMax ? nbBounds.at(2 * nb.axis)
                                                        : nbBounds.at(2 * nb.axis - 1);
                    if ( std::abs(coords.at(nb.axis) - faceCoord) < nbTol ) {
                        bcIds.push_back(nb.bcId);
                    }
                }
                if ( !bcIds.empty() ) {
                    out << " bc " << bcIds.size();
                    for ( int id : bcIds ) out << " " << id;
                }
                out << "\n";
            }

            // Periodic control node — 3 DOFs (IDs 1,2,3) with the Wong-style
            // DOF-BC mapping "bc 3 1 1 2" (first two DOFs constrained by BC 1,
            // the last by BC 2 — tuned to the percolation loading setup).
            oofem::FloatArray bounds;
            this->giveRegion(1)->defineBoundaries(bounds);
            oofem::FloatArray specimenDim(3);
            specimenDim.at(1) = bounds.at(2) - bounds.at(1);
            specimenDim.at(2) = bounds.at(4) - bounds.at(3);
            specimenDim.at(3) = bounds.at(6) - bounds.at(5);
            if ( periodic ) {
                out << "node " << ctlNode << " coords 3 " << std::scientific
                    << specimenDim.at(1) << " " << specimenDim.at(2) << " " << specimenDim.at(3)
                    << " ndofs 3 dofIDmask 3 1 2 3 bc 3 1 1 2\n";
            }

            // Voronoi elements: latticemt3D (inside) or latticemt3Dboundary
            // (periodic crossing). Cross-section vertices are Delaunay
            // vertices (dual mesh). Material is resolved via notch +
            // inclusion directives using the endpoint coords.
            int elemCounter = 0;
            const std::vector< int >structuralIds = emitCouplingFlag ? this->give3DStructuralElementIds() : std::vector< int >();
            oofem::FloatArray A(3), B(3);
            for ( int i = 0; i < this->giveNumberOfVoronoiLines(); i++ ) {
                int flag = this->giveVoronoiLine(i + 1)->giveOutsideFlag();
                const bool emitInside = ( flag == 0 );
                const bool emitBoundary = periodic && flag == 2;
                if ( !emitInside && !emitBoundary ) continue;

                this->giveVoronoiLine(i + 1)->giveLocalVertices(nodes);
                this->giveVoronoiLine(i + 1)->giveCrossSectionVertices(crossSectionNodes);

                // Drop TM elements *entirely* inside a delete-mode notch
                // (must mirror the pre-pass count above).
                if ( wasVoronoiOriginallyInsideDeletingNotch(nodes.at(1)) &&
                     wasVoronoiOriginallyInsideDeletingNotch(nodes.at(2)) ) continue;

                // Pre-substitution endpoint coords for material resolution.
                oofem::FloatArray cA(3), cB(3);
                this->giveVoronoiVertex(nodes.at(1))->giveCoordinates(cA);
                this->giveVoronoiVertex(nodes.at(2))->giveCoordinates(cB);
                int mat = resolveNotchMaterial(cA, cB, 1);
                mat = resolveInclusionMaterial(cA, cB, mat);
                auto bodyloadIt = bodyloadByMaterial.find(mat);

                if ( emitBoundary ) {
                    location.zero();
                    for ( int m = 0; m < 2; m++ ) {
                        if ( this->giveVoronoiVertex(nodes.at(m + 1))->giveOutsideFlag() == 1 ) {
                            location.at(m + 1) = this->giveVoronoiVertex(nodes.at(m + 1))->giveLocation();
                            nodes.at(m + 1) = this->giveVoronoiVertex(nodes.at(m + 1))->givePeriodicNode();
                        }
                    }

                    out << "latticemt3Dboundary " << ++elemCounter
                        << " nodes 3 " << nodes.at(1) << " " << nodes.at(2) << " " << ctlNode
                        << " crossSect " << mat << " mat " << mat
                        << " polycoords " << 3 * crossSectionNodes.giveSize();
                    for ( int m = 0; m < crossSectionNodes.giveSize(); m++ ) {
                        this->giveDelaunayVertex(crossSectionNodes.at(m + 1))->giveCoordinates(coords);
                        out << " " << coords.at(1) << " " << coords.at(2) << " " << coords.at(3);
                    }
                    if ( emitCouplingFlag ) {
                        oofem::IntArray crossSectionElements;
                        this->giveVoronoiLine(i + 1)->giveCrossSectionElements(crossSectionElements);
                        out << " couplingflag 1 couplingnumber " << crossSectionElements.giveSize();
                        for ( int m = 0; m < crossSectionElements.giveSize(); m++ ) {
                            int did = crossSectionElements.at(m + 1);
                            out << " " << structuralIds.at(did);
                        }
                    }
                    if ( bodyloadIt != bodyloadByMaterial.end() ) {
                        out << " bodyloads 1 " << bodyloadIt->second;
                    }
                    if ( emitLumpedCapacity ) {
                        out << " lumpedcapacity 1";
                    }
                    out << " location 2 " << location.at(1) << " " << location.at(2) << "\n";
                    continue;
                }

                out << "latticemt3D " << ++elemCounter
                    << " nodes 2 " << mapId(nodes.at(1)) << " " << mapId(nodes.at(2))
                    << " crossSect " << mat << " mat " << mat
                    << " polycoords " << 3 * crossSectionNodes.giveSize();
                for ( int m = 0; m < crossSectionNodes.giveSize(); m++ ) {
                    this->giveDelaunayVertex(crossSectionNodes.at(m + 1))->giveCoordinates(coords);
                    out << " " << coords.at(1) << " " << coords.at(2) << " " << coords.at(3);
                }
                if ( emitCouplingFlag ) {
                    oofem::IntArray crossSectionElements;
                    this->giveVoronoiLine(i + 1)->giveCrossSectionElements(crossSectionElements);
                    out << " couplingflag 1 couplingnumber " << crossSectionElements.giveSize();
                    for ( int m = 0; m < crossSectionElements.giveSize(); m++ ) {
                        int did = crossSectionElements.at(m + 1);
                        out << " " << structuralIds.at(did);
                    }
                }
                if ( bodyloadIt != bodyloadByMaterial.end() ) {
                    out << " bodyloads 1 " << bodyloadIt->second;
                }
                if ( emitLumpedCapacity ) {
                    out << " lumpedcapacity 1";
                }
                out << "\n";
            }

            injected = true;
            continue;
        }

        if ( !isConverterDirective(t) ) {
            std::string written = line_s;
            substitute(written);
            out << written << "\n";
        }
    }
}






















































void
Grid::givePOVOutput(const std::string &fileName)
{
    //    char fileName1 [ MAX_FILENAME_LENGTH + 10 ];

    this->giveVoronoiPOVOutput(fileName);

    this->giveDelaunayPOVOutput(fileName);
}


void
Grid::giveVoronoiPOVOutput(const std::string &fileName)
{
    //    FILE* outputStream = converter::fopen_or_die(fileName, "w");

    const std::string fileName1 = fileName + ".vor.line.pov";
    FILE *outputStream1 = converter::fopen_or_die(fileName1, "w");

    const std::string fileName2 = fileName + ".vor.cross.pov";
    FILE *outputStream2 = converter::fopen_or_die(fileName2, "w");


    oofem::FloatArray coord1, coord2;
    oofem::IntArray nodes, lines;
    for ( int i = 0; i < this->giveNumberOfVoronoiLines(); i++ ) {
        if ( giveVoronoiLine(i + 1)->giveOutsideFlag() == 0 || giveVoronoiLine(i + 1)->giveOutsideFlag() == 2 ) {
            giveVoronoiLine(i + 1)->giveLocalVertices(nodes);
            giveVoronoiVertex(nodes.at(1) )->giveCoordinates(coord1);
            giveVoronoiVertex(nodes.at(2) )->giveCoordinates(coord2);
            fprintf(outputStream1, "cylinder{<%e,%e,%e>,<%e,%e,%e>,r}\n", coord1.at(1), coord1.at(2), coord1.at(3), coord2.at(1), coord2.at(2), coord2.at(3) );
            giveVoronoiLine(i + 1)->giveCrossSectionElements(lines);
            for ( int m = 0; m < lines.giveSize(); m++ ) {
                giveDelaunayLine(lines.at(m + 1) )->giveLocalVertices(nodes);
                giveDelaunayVertex(nodes.at(1) )->giveCoordinates(coord1);
                giveDelaunayVertex(nodes.at(2) )->giveCoordinates(coord2);
                fprintf(outputStream2, "cylinder{<%e,%e,%e>,<%e,%e,%e>,r}\n", coord1.at(1), coord1.at(2), coord1.at(3), coord2.at(1), coord2.at(2), coord2.at(3) );
            }
        }
    }
}


void
Grid::giveDelaunayPOVOutput(const std::string &fileName)
{
    const std::string fileName1 = fileName + ".del.line.pov";
    FILE *outputStream1 = converter::fopen_or_die(fileName1, "w");

    const std::string fileName2 = fileName + ".del.cross.pov";
    FILE *outputStream2 = converter::fopen_or_die(fileName2, "w");

    const std::string fileName3 = fileName + ".del.crack.pov";
    FILE *outputStream3 = converter::fopen_or_die(fileName2, "w");


    oofem::FloatArray coord1, coord2;
    oofem::IntArray nodes, lines;
    for ( int i = 0; i < this->giveNumberOfDelaunayLines(); i++ ) {
        if ( giveDelaunayLine(i + 1)->giveOutsideFlag() == 0 || giveDelaunayLine(i + 1)->giveOutsideFlag() == 2 ) {
            giveDelaunayLine(i + 1)->giveLocalVertices(nodes);
            giveDelaunayVertex(nodes.at(1) )->giveCoordinates(coord1);
            giveDelaunayVertex(nodes.at(2) )->giveCoordinates(coord2);
            fprintf(outputStream1, "cylinder{<%e,%e,%e>,<%e,%e,%e>,r}\n", coord1.at(1), coord1.at(2), coord1.at(3), coord2.at(1), coord2.at(2), coord2.at(3) );
            giveDelaunayLine(i + 1)->giveCrossSectionElements(lines);
            for ( int m = 0; m < lines.giveSize(); m++ ) {
                giveVoronoiLine(lines.at(m + 1) )->giveLocalVertices(nodes);
                giveVoronoiVertex(nodes.at(1) )->giveCoordinates(coord1);
                giveVoronoiVertex(nodes.at(2) )->giveCoordinates(coord2);
                fprintf(outputStream2, "cylinder{<%e,%e,%e>,<%e,%e,%e>,r}\n", coord1.at(1), coord1.at(2), coord1.at(3), coord2.at(1), coord2.at(2), coord2.at(3) );
            }
            giveDelaunayLine(i + 1)->giveCrossSectionVertices(nodes);
            //Not working
            fprintf(outputStream3, "polygon{%d", nodes.giveSize() + 1);
            for ( int k = 0; k < nodes.giveSize(); k++ ) {
                giveVoronoiVertex(nodes.at(k + 1) )->giveCoordinates(coord1);
                fprintf(outputStream3, ",<%e,%e,%e>", coord1.at(1), coord1.at(2), coord1.at(3) );
            }
            //Close it
            giveVoronoiVertex(nodes.at(1) )->giveCoordinates(coord1);
            fprintf(outputStream3, ",<%e,%e,%e>", coord1.at(1), coord1.at(2), coord1.at(3) );
            fprintf(outputStream3, "}\n");
        }
    }
}


void
Grid::giveVoronoiCellVTKOutput(FILE *outputStream)
{
    //Here should go the code for the Voronoi nodes

    oofem::FloatArray coords;
    oofem::IntArray nodes;
    oofem::IntArray crossSectionNodes;
    Vertex *delaunayVertex;
    Line *delaunayLine;

    FILE *lengthFile;

    //Cells for Delaunay nodes in the specimen
    oofem::IntArray localDelaunayLines;
    int numberOfCells = 0;
    for ( int i = 0; i < this->giveNumberOfDelaunayVertices(); i++ ) {
        if ( this->giveDelaunayVertex(i + 1)->giveOutsideFlag() == 0 || this->giveDelaunayVertex(i + 1)->giveOutsideFlag() == 2 ) {
            this->giveDelaunayVertex(i + 1)->giveLocalLines(localDelaunayLines);
            numberOfCells += localDelaunayLines.giveSize();
        }
    }

    //Nodes for Voronoi nodes in the specimen
    int numberOfNodes = 0;
    for ( int i = 0; i < this->giveNumberOfVoronoiVertices(); i++ ) {
        if ( this->giveVoronoiVertex(i + 1)->giveOutsideFlag() == 0 || this->giveVoronoiVertex(i + 1)->giveOutsideFlag() == 2 ) {
            numberOfNodes++;
        }
    }

    //Start with VTK output
    fprintf(outputStream, "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n");
    fprintf(outputStream, "<UnstructuredGrid>\n");
    fprintf(outputStream, "<Piece NumberOfPoints=\"%d\" NumberOfCells=\"%d\">\n", numberOfNodes, numberOfCells);
    // export nodes in region as vtk vertices

    fprintf(outputStream, "<Points>\n");
    fprintf(outputStream, "<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n");

    int nodeCounter = 0;
    oofem::IntArray nodeConverter(this->giveNumberOfVoronoiVertices() );
    for ( int i = 0; i < this->giveNumberOfVoronoiVertices(); i++ ) {
        if ( this->giveVoronoiVertex(i + 1)->giveOutsideFlag() == 0 || this->giveVoronoiVertex(i + 1)->giveOutsideFlag() == 2 ) {
            nodeCounter++;
            nodeConverter.at(i + 1) = nodeCounter;
            this->giveVoronoiVertex(i + 1)->giveCoordinates(coords);
            for ( int i = 0; i < 3; i++ ) {
                fprintf(outputStream, "%e ", coords.at(i + 1) );
            }
            fprintf(outputStream, "\n");
        }
    }

    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "</Points>\n");

    fprintf(outputStream, "<Cells>\n");
    fprintf(outputStream, " <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n");

    oofem::IntArray crossSectionVertices;
    for ( int i = 0; i < this->giveNumberOfDelaunayVertices(); i++ ) {
        if ( this->giveDelaunayVertex(i + 1)->giveOutsideFlag() == 0 || this->giveDelaunayVertex(i + 1)->giveOutsideFlag() == 2 ) {
            this->giveDelaunayVertex(i + 1)->giveLocalLines(localDelaunayLines);
            for ( int m = 0; m < localDelaunayLines.giveSize(); m++ ) {
                this->giveDelaunayLine(localDelaunayLines.at(m + 1) )->giveCrossSectionVertices(crossSectionVertices);
                for ( int k = 0; k < crossSectionVertices.giveSize(); k++ ) {
                    fprintf(outputStream, "%d ", nodeConverter.at(crossSectionVertices.at(k + 1) ) - 1);
                }
                fprintf(outputStream, "\n");
            }
        }
    }
    fprintf(outputStream, "</DataArray>\n");

    int offsetCounter = 0;
    fprintf(outputStream, " <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n");
    for ( int i = 0; i < this->giveNumberOfDelaunayVertices(); i++ ) {
        if ( this->giveDelaunayVertex(i + 1)->giveOutsideFlag() == 0 || this->giveDelaunayVertex(i + 1)->giveOutsideFlag() == 2 ) {
            this->giveDelaunayVertex(i + 1)->giveLocalLines(localDelaunayLines);
            for ( int m = 0; m < localDelaunayLines.giveSize(); m++ ) {
                this->giveDelaunayLine(localDelaunayLines.at(m + 1) )->giveCrossSectionVertices(crossSectionVertices);
                offsetCounter += crossSectionVertices.giveSize();
                fprintf(outputStream, "%d ", offsetCounter);
            }
        }
    }
    fprintf(outputStream, "\n");
    fprintf(outputStream, "</DataArray>\n");

    fprintf(outputStream, " <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n");
    for ( int i = 0; i < numberOfCells; i++ ) {
        fprintf(outputStream, "7 ");
    }
    fprintf(outputStream, "\n");
    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "</Cells>\n");
    fprintf(outputStream, "</Piece>\n");
    fprintf(outputStream, "</UnstructuredGrid>\n</VTKFile>");

    return;
}



void
Grid::giveDelaunayElementVTKOutput(FILE *outputStream)
{
    //Here should go the code for the Voronoi nodes

    //This should be extended to write out also material properties.
    //In this way, it would be possible to show the mesh with projected properties without having to run any analyses.

    int numberOfNodes, numberOfLines;
    oofem::FloatArray coords;
    oofem::IntArray nodes;
    oofem::IntArray crossSectionNodes;
    Vertex *delaunayVertex;
    Line *delaunayLine;

    FILE *lengthFile;


    fprintf(outputStream, "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n");
    fprintf(outputStream, "<UnstructuredGrid>\n");

    numberOfNodes = 0;

    //This needs to be changed for periodic cells. If elements cross the boundary then the nodes should be included as well.
    //Thus, it needs to be written differently to allow for the case of crossing nodes
    //Also, the structure should be changed so that info on material or cross-sections could be written which originate from underlying meso-structure.


    for ( int inode = 0; inode < this->giveNumberOfDelaunayVertices(); inode++ ) {
        if ( this->giveDelaunayVertex(inode + 1)->giveOutsideFlag() == 0 || this->giveDelaunayVertex(inode + 1)->giveOutsideFlag() == 2 ) {
            numberOfNodes++;
        }
    }

    numberOfLines = 0;
    for ( int iline = 0; iline < this->giveNumberOfDelaunayLines(); iline++ ) {
        if ( this->giveDelaunayLine(iline + 1)->giveOutsideFlag() == 0 || this->giveDelaunayLine(iline + 1)->giveOutsideFlag() == 3 ) {
            numberOfLines++;
        }
    }

    printf("numberOfLines = %d\n", numberOfLines);

    fprintf(outputStream, "<Piece NumberOfPoints=\"%d\" NumberOfCells=\"%d\">\n", numberOfNodes, numberOfLines);
    // export nodes in region as vtk vertices

    fprintf(outputStream, "<Points>\n <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\"> \n");

    oofem::IntArray nodeConverter(this->giveNumberOfDelaunayVertices() );
    int newNodeNumber = 0;
    for ( int inode = 0; inode < this->giveNumberOfDelaunayVertices(); inode++ ) {
        if ( this->giveDelaunayVertex(inode + 1)->giveOutsideFlag() == 0 || this->giveDelaunayVertex(inode + 1)->giveOutsideFlag() == 2 ) {
            newNodeNumber++;
            nodeConverter.at(inode + 1) = newNodeNumber;
            delaunayVertex = this->giveDelaunayVertex(inode + 1);
            delaunayVertex->giveCoordinates(coords);
            for ( int i = 1; i <= 3; i++ ) {
                fprintf(outputStream, "%e ", coords.at(i) );
            }
            fprintf(outputStream, "\n");
        }
    }

    fprintf(outputStream, "</DataArray>\n</Points>\n");

    fprintf(outputStream, "<Cells>\n");
    // output the connectivity data
    fprintf(outputStream, "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n");
    //

    for ( int i = 0; i <  this->giveNumberOfDelaunayLines(); i++ ) {
        if ( this->giveDelaunayLine(i + 1)->giveOutsideFlag() == 0 || this->giveDelaunayLine(i + 1)->giveOutsideFlag() == 3 ) {
            delaunayLine = this->giveDelaunayLine(i + 1);
            delaunayLine->giveLocalVertices(nodes);
            delaunayLine->giveCrossSectionVertices(crossSectionNodes);
            fprintf(outputStream, "%d %d ", nodeConverter.at(nodes.at(1) ) - 1, nodeConverter.at(nodes.at(2) ) - 1);
        }
    }
    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n");

    for ( int i = 0; i < numberOfLines; i++ ) {
        fprintf(outputStream, "%d ", 2 * ( i + 1 ) );
    }

    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\"> ");
    for ( int cell = 0; cell < numberOfLines; cell++ ) {
        fprintf(outputStream, "%d ", 3);
    }
    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "</Cells>\n");
    fprintf(outputStream, "</Piece>\n");
    fprintf(outputStream, "</UnstructuredGrid>\n</VTKFile>");

    return;
}



void
Grid::giveVoronoiCrossSectionVTKOutput(FILE *outputStream)
{
}





void
Grid::giveVoronoiElementVTKOutput(FILE *outputStream)
{
    //Here should go the code for the Voronoi nodes

    int numberOfNodes, numberOfLines;
    oofem::FloatArray coords;
    oofem::IntArray nodes;
    oofem::IntArray crossSectionNodes;
    Vertex *voronoiVertex;
    Line *voronoiLine;

    FILE *lengthFile;


    fprintf(outputStream, "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n");
    fprintf(outputStream, "<UnstructuredGrid>\n");

    numberOfNodes = 0;

    for ( int inode = 0; inode < this->giveNumberOfVoronoiVertices(); inode++ ) {
        if ( this->giveVoronoiVertex(inode + 1)->giveOutsideFlag() == 0 || this->giveVoronoiVertex(inode + 1)->giveOutsideFlag() == 1 || this->giveVoronoiVertex(inode + 1)->giveOutsideFlag() == 2 ) {
            numberOfNodes++;
        }
    }

    numberOfLines = 0;
    for ( int iline = 0; iline < this->giveNumberOfVoronoiLines(); iline++ ) {
        if ( this->giveVoronoiLine(iline + 1)->giveOutsideFlag() == 0 || this->giveVoronoiLine(iline + 1)->giveOutsideFlag() == 2 || this->giveVoronoiLine(iline + 1)->giveOutsideFlag() == 3 ) {
            numberOfLines++;
        }
    }


    fprintf(outputStream, "<Piece NumberOfPoints=\"%d\" NumberOfCells=\"%d\">\n", numberOfNodes, numberOfLines);
    // export nodes in region as vtk vertices

    fprintf(outputStream, "<Points>\n <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n");

    int nodeCounter = 0;
    oofem::IntArray nodeConverter(this->giveNumberOfVoronoiVertices() );
    for ( int inode = 0; inode < this->giveNumberOfVoronoiVertices(); inode++ ) {
        if ( this->giveVoronoiVertex(inode + 1)->giveOutsideFlag() == 0 || this->giveVoronoiVertex(inode + 1)->giveOutsideFlag() == 1 || this->giveVoronoiVertex(inode + 1)->giveOutsideFlag() == 2 ) {
            nodeCounter++;
            nodeConverter.at(inode + 1) = nodeCounter;
            voronoiVertex = this->giveVoronoiVertex(inode + 1);
            voronoiVertex->giveCoordinates(coords);
            for ( int i = 1; i <= 3; i++ ) {
                fprintf(outputStream, "%e ", coords.at(i) );
            }
            fprintf(outputStream, "\n");
        }
    }

    fprintf(outputStream, "</DataArray>\n</Points>\n");

    fprintf(outputStream, "<Cells>\n");
    // output the connectivity data
    fprintf(outputStream, " <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n");
    //

    for ( int i = 0; i < this->giveNumberOfVoronoiLines(); i++ ) {
        if ( this->giveVoronoiLine(i + 1)->giveOutsideFlag() == 0 ||  this->giveVoronoiLine(i + 1)->giveOutsideFlag() == 2 || this->giveVoronoiLine(i + 1)->giveOutsideFlag() == 3 ) {
            voronoiLine = this->giveVoronoiLine(i + 1);
            voronoiLine->giveLocalVertices(nodes);
            voronoiLine->giveCrossSectionVertices(crossSectionNodes);
            fprintf(outputStream, "%d %d ",  nodeConverter.at(nodes.at(1) ) - 1, nodeConverter.at(nodes.at(2) ) - 1);
        }
    }
    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, " <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\"> ");

    for ( int i = 0; i <  numberOfLines; i++ ) {
        fprintf(outputStream, "%d ", 2 * ( i + 1 ) );
    }

    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, " <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\"> ");
    for ( int cell = 0; cell <  numberOfLines; cell++ ) {
        fprintf(outputStream, "%d ", 3);
    }
    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "</Cells>\n");
    fprintf(outputStream, "</Piece>\n");
    fprintf(outputStream, "</UnstructuredGrid>\n</VTKFile>");

    return;
}



void
Grid::giveDelaunayCrossSectionVTKOutput(FILE *outputStream)
{
}



void
Grid::createRankTable(oofem::IntArray &rankVector, oofem::FloatArray &randomNumbers) {
    int size = randomNumbers.giveSize();
    rankVector.resize(size);

    double *random = new double [ size ];
    for ( int i = 0; i < size; i++ ) {
        random [ i ] = randomNumbers.at(i + 1);
    }

    int *conversion = new int [ size ];
    int *rank = new int [ size ];
    double *sortedRandom = new double [ size ];

    //Test the indexx-function

    //Sort the field using indexx
    conversion--;
    random--;
    rank--;

    indexx(size, random, conversion);

    for ( int i = 1; i <= size; i++ ) {
        rank [ conversion [ i ] ] = i;
    }

    rank++;
    conversion++;
    random++;

    for ( int i = 0; i < size; i++ ) {
        rankVector.at(i + 1) = rank [ i ];
    }

    delete[] random;
    delete[] conversion;
    delete[] rank;
    delete[] sortedRandom;

    return;
}


void
Grid::sortRandomNumbers(oofem::FloatArray &sortedRandomNumbers, oofem::FloatArray &randomNumbers) {
    int size = randomNumbers.giveSize();
    sortedRandomNumbers.resize(size);
    double *random = new double [ size ];
    for ( int i = 0; i < size; i++ ) {
        random [ i ] = randomNumbers.at(i + 1);
    }

    int *conversion = new int [ size ];
    double *sortedRandom = new double [ size ];

    //Test the indexx-function

    //Sort the field using indexx
    conversion--;
    random--;
    sortedRandom--;

    indexx(size, random, conversion);
    for ( int i = 1; i <= size; i++ ) {
        sortedRandom [ i ] = random [ conversion [ i ] ];
    }

    random++;
    sortedRandom++;
    conversion++;

    for ( int i = 0; i < size; i++ ) {
        sortedRandomNumbers.at(i + 1) = sortedRandom [ i ];
    }

    printf("Sorting done\n");

    delete[] sortedRandom;
    delete[] conversion;
    delete[] random;

    return;
}




double Grid::ran1(long *idum)
{
    long k;
    static long iy = 0;
    static long iv[ NTAB ];
    float temp;

    if ( * idum <= 0 || !iy ) {
        if ( -( * idum ) < 1 ) {
            * idum = 1;
        } else {
            * idum = -( * idum );
        }

        for ( int j = NTAB + 7; j >= 0; j-- ) {
            k = ( * idum ) / IQ;
            * idum = IA * ( * idum - k * IQ ) - IR * k;
            if ( * idum < 0 ) {
                * idum += IM;
            }

            if ( j < NTAB ) {
                iv [ j ] = * idum;
            }
        }

        iy = iv [ 0 ];
    }

    k = ( * idum ) / IQ;
    * idum = IA * ( * idum - k * IQ ) - IR * k;
    if ( * idum < 0 ) {
        * idum += IM;
    }

    int j = iy / NDIV;
    iy = iv [ j ];
    iv [ j ] = * idum;
    if ( ( temp = AM * iy ) > RNMX ) {
        return RNMX;
    } else {
        return temp;
    }
}





double Grid::dpolyValue(int n, double a[], double x)
{
    int i;
    double value;
    value = 0.0;
    for ( i = n - 1; 0 <= i; i-- ) {
        value = value * x + a [ i ];
    }

    return value;
}


#define SWAP(a, b) itemp = ( a ); ( a ) = ( b ); ( b ) = itemp;
#define M 7
#define NSTACK 50

void Grid::indexx(int n, double arr[], int indx[])
{
    int i, indxt, ir = n, itemp, j, k, l = 1;
    int jstack = 0, *istack;
    double a;

    istack = ivector(1, NSTACK);

    for ( j = 1; j <= n; j++ ) {
        indx [ j ] = j;
    }
    for ( ; ; ) {
        if ( ir - l < M ) {
            for ( j = l + 1; j <= ir; j++ ) {
                indxt = indx [ j ];
                a = arr [ indxt ];
                for ( i = j - 1; i >= l; i-- ) {
                    if ( arr [ indx [ i ] ] <= a ) {
                        break;
                    }
                    indx [ i + 1 ] = indx [ i ];
                }
                indx [ i + 1 ] = indxt;
            }
            if ( jstack == 0 ) {
                break;
            }
            ir = istack [ jstack-- ];
            l = istack [ jstack-- ];
        } else {
            k = ( l + ir ) >> 1;
            SWAP(indx [ k ], indx [ l + 1 ]);
            if ( arr [ indx [ l ] ] > arr [ indx [ ir ] ] ) {
                SWAP(indx [ l ], indx [ ir ])
            }
            if ( arr [ indx [ l + 1 ] ] > arr [ indx [ ir ] ] ) {
                SWAP(indx [ l + 1 ], indx [ ir ])
            }
            if ( arr [ indx [ l ] ] > arr [ indx [ l + 1 ] ] ) {
                SWAP(indx [ l ], indx [ l + 1 ])
            }
            i = l + 1;
            j = ir;
            indxt = indx [ l + 1 ];
            a = arr [ indxt ];
            for ( ; ; ) {
                do {
                    i++;
                } while ( arr [ indx [ i ] ] < a );
                do {
                    j--;
                } while ( arr [ indx [ j ] ] > a );
                if ( j < i ) {
                    break;
                }
                SWAP(indx [ i ], indx [ j ])
            }
            indx [ l + 1 ] = indx [ j ];
            indx [ j ] = indxt;
            jstack += 2;
            if ( jstack > NSTACK ) {
                printf("Error in indexx: NSTACK too small in indexx.");
                std::exit(1);
            }
            if ( ir - i + 1 >= j - l ) {
                istack [ jstack ] = ir;
                istack [ jstack - 1 ] = i;
                ir = j - 1;
            } else {
                istack [ jstack ] = j - 1;
                istack [ jstack - 1 ] = l;
                l = i;
            }
        }
    }
    free_ivector(istack, 1, NSTACK);
}



#define NR_END 1
#define FREE_ARG char *
int *Grid::ivector(int nl, int nh)
{
    int *v;

    v = ( int * ) malloc( ( size_t ) ( ( nh - nl + 1 + NR_END ) * sizeof( int ) ) );
    if ( !v ) {
        printf("allocation failure in ivector()");
        std::exit(1);
    }
    return v - nl + NR_END;
}

void Grid::free_ivector(int *v, int nl, int nh)
{
    free( ( FREE_ARG ) ( v + nl - NR_END ) );
}



void Grid::giveVtkOutput2(const std::string &fileName, int nb_of_mt)
{
    FILE *outputStream;


    if ( periodicityFlag.at(1) != 1 &&
         periodicityFlag.at(2) != 1 &&
         periodicityFlag.at(3) != 1 ) {
        const std::string fname = fileName + ".voronoicell.vtu";
        if ( FILE *f = converter::fopen_or_die(fname, "w") ) {
            giveVoronoiCellVTKOutput(f);
            std::fclose(f);
        }
    }


    for (int imat = 1; imat <= nb_of_mt; ++imat) {
        const std::string fname =
            fileName + ".delaunayelement.mat" + std::to_string(imat) + ".vtu";

        if ( FILE *f = converter::fopen_or_die(fname, "w") ) {
            giveDelaunayElementVTKOutput2(f, imat);
            std::fclose(f);
        }
    }

    // Fibre beam elements
    const std::string fname2 = fileName + ".fibre.beamElement.vtu";
    if ( FILE *f = converter::fopen_or_die(fname2, "w") ) {
        giveBeamElementVTKOutput(f);
        std::fclose(f);
    }

    // Fibre link elements
    const std::string fname3 = fileName + ".fibre.linkElement.vtu";
    if ( FILE *f = converter::fopen_or_die(fname3, "w") ) {
        giveLinkElementVTKOutput(f);
        std::fclose(f);
    }

    // Voronoi elements
    const std::string fname4 = fileName + ".voronoielement.vtu";
    if ( FILE *f = converter::fopen_or_die(fname4, "w") ) {
        giveVoronoiElementVTKOutput(f);
        std::fclose(f);
    }


    return;
}






void
Grid::giveDelaunayElementVTKOutput2(FILE *outputStream, int nb_mtx)
{
    //Here should go the code for the Voronoi nodes

    //This should be extended to write out also material properties.
    //In this way, it would be possible to show the mesh with projected properties without having to run any analyses.

    int numberOfNodes, numberOfLines;
    oofem::FloatArray coords;
    oofem::IntArray nodes;
    oofem::IntArray crossSectionNodes;
    Vertex *delaunayVertex;
    Line *delaunayLine;

    FILE *lengthFile;


    fprintf(outputStream, "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n");
    fprintf(outputStream, "<UnstructuredGrid>\n");

    numberOfNodes = 0;

    //we eventually keep all nodes so as to display lines which cross boundaries


    for ( int inode = 0; inode < this->giveNumberOfDelaunayVertices(); inode++ ) {
        //if ( this->giveDelaunayVertex(inode + 1)->giveOutsideFlag() == 0 || this->giveDelaunayVertex(inode + 1)->giveOutsideFlag() == 2 ) {
        numberOfNodes++;
        // }
    }

    // Resolve each line's material on the fly: the Delaunay line objects never
    // carry the per-element material the SM writer computes, so we recompute it
    // from the endpoint coordinates (notch + inclusion resolution, matrix = 1).
    // This lets the mesh be shown with projected materials without an analysis.
    auto lineMaterial = [&]( int lineIndex ) -> int {
        oofem::IntArray ep;
        oofem::FloatArray cA, cB;
        this->giveDelaunayLine(lineIndex)->giveLocalVertices(ep);
        if ( ep.giveSize() != 2 ) {
            return 0;
        }
        this->giveDelaunayVertex(ep.at(1) )->giveCoordinates(cA);
        this->giveDelaunayVertex(ep.at(2) )->giveCoordinates(cB);
        int mat = this->resolveNotchMaterial(cA, cB, 1);
        mat = this->resolveInclusionMaterial(cA, cB, mat);
        return mat;
    };

    // A line is part of the drawn mesh only if both endpoints are kept (not
    // outside the domain) and it has a valid dual cross-section — the same
    // criterion the SM writer uses, so the VTU matches the emitted element set.
    auto lineKept = [&]( int lineIndex ) -> bool {
        oofem::IntArray ep, cs;
        this->giveDelaunayLine(lineIndex)->giveLocalVertices(ep);
        if ( ep.giveSize() != 2 ) {
            return false;
        }
        if ( this->giveDelaunayVertex(ep.at(1) )->giveOutsideFlag() == 1 ||
             this->giveDelaunayVertex(ep.at(2) )->giveOutsideFlag() == 1 ) {
            return false;
        }
        this->giveDelaunayLine(lineIndex)->giveCrossSectionVertices(cs);
        if ( cs.giveSize() < 2 || cs.at(1) == 0 || cs.at(2) == 0 ) {
            return false;
        }
        return true;
    };

    numberOfLines = 0;
    for ( int iline = 0; iline < this->giveNumberOfDelaunayLines(); iline++ ) {
        if ( lineKept(iline + 1) && lineMaterial(iline + 1) == nb_mtx ) {
            numberOfLines++;
        }
    }


    fprintf(outputStream, "<Piece NumberOfPoints=\"%d\" NumberOfCells=\"%d\">\n", numberOfNodes, numberOfLines);
    // export nodes in region as vtk vertices

    fprintf(outputStream, "<Points>\n <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\"> \n");

    // new numeratation of nodes
    oofem::IntArray nodeConverter(this->giveNumberOfDelaunayVertices() );
    int newNodeNumber = 0;
    for ( int inode = 0; inode < this->giveNumberOfDelaunayVertices(); inode++ ) {
        //if ( this->giveDelaunayVertex(inode + 1)->giveOutsideFlag() == 0 || this->giveDelaunayVertex(inode + 1)->giveOutsideFlag() == 2 ) {
        newNodeNumber++;
        nodeConverter.at(inode + 1) = newNodeNumber;
        delaunayVertex = this->giveDelaunayVertex(inode + 1);
        delaunayVertex->giveCoordinates(coords);
        for ( int i = 1; i <= 3; i++ ) {
            fprintf(outputStream, "%e ", coords.at(i) );
        }
        fprintf(outputStream, "\n");
        //}
    }

    fprintf(outputStream, "</DataArray>\n</Points>\n");

    fprintf(outputStream, "<Cells>\n");
    // output the connectivity data
    fprintf(outputStream, "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n");
    //

    for ( int i = 0; i <  this->giveNumberOfDelaunayLines(); i++ ) {
        if ( lineKept(i + 1) && lineMaterial(i + 1) == nb_mtx ) {
            {
                delaunayLine = this->giveDelaunayLine(i + 1);
                delaunayLine->giveLocalVertices(nodes);
                delaunayLine->giveCrossSectionVertices(crossSectionNodes);
                fprintf(outputStream, "%d %d ", nodeConverter.at(nodes.at(1) ) - 1, nodeConverter.at(nodes.at(2) ) - 1);
            }
        }
    }
    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n");

    for ( int i = 0; i < numberOfLines; i++ ) {
        fprintf(outputStream, "%d ", 2 * ( i + 1 ) );
    }

    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\"> ");
    for ( int cell = 0; cell < numberOfLines; cell++ ) {
        fprintf(outputStream, "%d ", 3);
    }
    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "</Cells>\n");
    fprintf(outputStream, "</Piece>\n");
    fprintf(outputStream, "</UnstructuredGrid>\n</VTKFile>");

    return;
}

// visualise lattice beams and lattice links

void
Grid::giveBeamElementVTKOutput(FILE *outputStream)
{ // give VTK output for fibre (part I : only beam elements)
    int numberOfNodes, numberOfLines;
    oofem::FloatArray coords;
    oofem::IntArray nodes;
    oofem::IntArray crossSectionNodes;
    Vertex *delaunayVertex;
    Line *delaunayLine;


    fprintf(outputStream, "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n");
    fprintf(outputStream, "<UnstructuredGrid>\n");

    numberOfNodes = this->giveNumberOfReinforcementNode();

    //This needs to be changed for periodic cells. If elements cross the boundary then the nodes should be included as well.
    //Thus, it needs to be written differently to allow for the case of crossing nodes
    //Also, the structure should be changed so that info on material or cross-sections could be written which originate from underlying meso-structure.

    numberOfLines = 0;
    for ( int iline = 0; iline < this->giveNumberOfLatticeBeams(); iline++ ) {
        if ( this->giveLatticeBeam(iline + 1)->giveOutsideFlag() != 1 ) {
            numberOfLines++;
        }
    }


    fprintf(outputStream, "<Piece NumberOfPoints=\"%d\" NumberOfCells=\"%d\">\n", numberOfNodes, numberOfLines);
    // export nodes in region as vtk vertices

    fprintf(outputStream, "<Points>\n <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\"> \n");

    // writing of nodes

    for ( int inode = 0; inode < this->giveNumberOfReinforcementNode(); inode++ ) {
        delaunayVertex = this->giveReinforcementNode(inode + 1);
        delaunayVertex->giveCoordinates(coords);
        for ( int i = 1; i <= 3; i++ ) {
            fprintf(outputStream, "%e ", coords.at(i) );
        }
        fprintf(outputStream, "\n");
    }


    fprintf(outputStream, "</DataArray>\n</Points>\n");

    fprintf(outputStream, "<Cells>\n");
    // output the connectivity data
    fprintf(outputStream, "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n");
    //

    printf("Lattice beams: %d\n", this->giveNumberOfLatticeBeams());

    for ( int i = 0; i <  this->giveNumberOfLatticeBeams(); i++ ) {
        if ( this->giveLatticeBeam(i + 1)->giveOutsideFlag() != 1 ) {
            delaunayLine = this->giveLatticeBeam(i + 1);
            delaunayLine->giveLocalVertices(nodes);
            fprintf(outputStream, "%d %d ",
                    +nodes.at(1) - 1,
                    +nodes.at(2)  - 1);
        }
    }
    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n");

    for ( int i = 0; i < numberOfLines; i++ ) {
        fprintf(outputStream, "%d ", 2 * ( i + 1 ) );
    }

    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\"> ");
    for ( int cell = 0; cell < numberOfLines; cell++ ) {
        fprintf(outputStream, "%d ", 3);
    }
    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "</Cells>\n");
    fprintf(outputStream, "</Piece>\n");
    fprintf(outputStream, "</UnstructuredGrid>\n</VTKFile>");

    return;
}

oofem::FloatArray Grid::triBarycentre(int triIndex) const
{
    const Tri &t = tris [ triIndex ];

    oofem::FloatArray x1 = getX(t.n1);
    oofem::FloatArray x2 = getX(t.n2);
    oofem::FloatArray x3 = getX(t.n3);

    oofem::FloatArray b(3);
    b.at(1) = ( x1.at(1) + x2.at(1) + x3.at(1) ) / 3.0;
    b.at(2) = ( x1.at(2) + x2.at(2) + x3.at(2) ) / 3.0;
    b.at(3) = ( x1.at(3) + x2.at(3) + x3.at(3) ) / 3.0;

    return b;
}

void
Grid::giveLinkElementVTKOutput(FILE *outputStream)
{ // give VTK output for fibre (part I : only beam elements)
    int numberOfNodes, numberOfLines;
    oofem::FloatArray coords;
    oofem::IntArray nodes;
    oofem::IntArray crossSectionNodes;
    Vertex *delaunayVertex;
    Line *delaunayLine;


    fprintf(outputStream, "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n");
    fprintf(outputStream, "<UnstructuredGrid>\n");

    numberOfNodes = this->giveNumberOfDelaunayVertices() + this->giveNumberOfReinforcementNode();

    //This needs to be changed for periodic cells. If elements cross the boundary then the nodes should be included as well.
    //Thus, it needs to be written differently to allow for the case of crossing nodes
    //Also, the structure should be changed so that info on material or cross-sections could be written which originate from underlying meso-structure.

    numberOfLines = 0;
    for ( int iline = 0; iline < this->giveNumberOfLatticeLinks(); iline++ ) {
        if ( this->giveLatticeLink(iline + 1)->giveOutsideFlag() != 1 ) {
            numberOfLines++;
        }
    }


    fprintf(outputStream, "<Piece NumberOfPoints=\"%d\" NumberOfCells=\"%d\">\n", numberOfNodes, numberOfLines);
    // export nodes in region as vtk vertices

    fprintf(outputStream, "<Points>\n <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\"> \n");

    // writing of nodes


    for ( int inode = 0; inode < this->giveNumberOfDelaunayVertices(); inode++ ) {
        delaunayVertex = this->giveDelaunayVertex(inode + 1);
        delaunayVertex->giveCoordinates(coords);
        for ( int i = 1; i <= 3; i++ ) {
            fprintf(outputStream, "%e ", coords.at(i) );
        }
        fprintf(outputStream, "\n");
    }


    for ( int inode = 0; inode < this->giveNumberOfReinforcementNode(); inode++ ) {
        delaunayVertex = this->giveReinforcementNode(inode + 1);
        delaunayVertex->giveCoordinates(coords);
        for ( int i = 1; i <= 3; i++ ) {
            fprintf(outputStream, "%e ", coords.at(i) );
        }
        fprintf(outputStream, "\n");
    }


    fprintf(outputStream, "</DataArray>\n</Points>\n");

    fprintf(outputStream, "<Cells>\n");
    // output the connectivity data
    fprintf(outputStream, "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n");
    //

    printf("Lattice links: %d\n", this->giveNumberOfLatticeLinks());

    for ( int i = 0; i <  this->giveNumberOfLatticeLinks(); i++ ) {
        if ( this->giveLatticeLink(i + 1)->giveOutsideFlag() != 1 ) {
            delaunayLine = this->giveLatticeLink(i + 1);
            delaunayLine->giveLocalVertices(nodes);
            fprintf(outputStream, "%d %d ",
                    this->giveNumberOfDelaunayVertices() +  nodes.at(1) - 1,
                    nodes.at(2)  - 1);
        }
    }
    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n");

    for ( int i = 0; i < numberOfLines; i++ ) {
        fprintf(outputStream, "%d ", 2 * ( i + 1 ) );
    }

    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\"> ");
    for ( int cell = 0; cell < numberOfLines; cell++ ) {
        fprintf(outputStream, "%d ", 3);
    }
    fprintf(outputStream, "</DataArray>\n");
    fprintf(outputStream, "</Cells>\n");
    fprintf(outputStream, "</Piece>\n");
    fprintf(outputStream, "</UnstructuredGrid>\n</VTKFile>");

    return;
}

oofem::IntArray Grid::findDelaunayNodesWithinBox(oofem::FloatArray coord, double TOL)
{ // function created to allow other objects to use the localizer
    nodeContainerType nodeSet;
    delaunayLocalizer->giveAllNodesWithinBox(nodeSet, coord, TOL, 0);

    oofem::IntArray nodeSetNumbers(nodeSet.size() );
    for (int i = 1; i < 1 + nodeSetNumbers.giveSize(); i++) {
        nodeSetNumbers.at(i) = * nodeSet.begin();
        nodeSet.pop_front();
    }

    return nodeSetNumbers;
}

//****************************************************************************80



int Grid::r8mat_solve(int n, int rhs_num, double a[])

//****************************************************************************80
//
//  Purpose:
//
//    R8MAT_SOLVE uses Gauss-Jordan elimination to solve an N by N linear system.
//
//  Discussion:
//
//    A R8MAT is a doubly dimensioned array of double precision values, which
//    may be stored as a vector in column-major order.
//
//    Entry A(I,J) is stored as A[I+J*N]
//
//  Licensing:
//
//    This code is distributed under the GNU LGPL license.
//
//  Modified:
//
//    29 August 2003
//
//  Author:
//
//    John Burkardt
//
//  Parameters:
//
//    Input, int N, the order of the matrix.
//
//    Input, int RHS_NUM, the number of right hand sides.  RHS_NUM
//    must be at least 0.
//
//    Input/output, double A[N*(N+RHS_NUM)], contains in rows and columns 1
//    to N the coefficient matrix, and in columns N+1 through
//    N+RHS_NUM, the right hand sides.  On output, the coefficient matrix
//    area has been destroyed, while the right hand sides have
//    been overwritten with the corresponding solutions.
//
//    Output, int R8MAT_SOLVE, singularity flag.
//    0, the matrix was not singular, the solutions were computed;
//    J, factorization failed on step J, and the solutions could not
//    be computed.
//
{
    double apivot;
    double factor;
    int i;
    int ipivot;
    int j;
    int k;
    double temp;

    for ( j = 0; j < n; j++ ) {
        //
        //  Choose a pivot row.
        //
        ipivot = j;
        apivot = a [ j + j * n ];

        for ( i = j; i < n; i++ ) {
            if ( fabs(apivot) < fabs(a [ i + j * n ]) ) {
                apivot = a [ i + j * n ];
                ipivot = i;
            }
        }

        if ( apivot == 0.0 ) {
            return j;
        }
        //
        //  Interchange.
        //
        for ( i = 0; i < n + rhs_num; i++ ) {
            temp          = a [ ipivot + i * n ];
            a [ ipivot + i * n ] = a [ j + i * n ];
            a [ j + i * n ]      = temp;
        }
        //
        //  A(J,J) becomes 1.
        //
        a [ j + j * n ] = 1.0;
        for ( k = j; k < n + rhs_num; k++ ) {
            a [ j + k * n ] = a [ j + k * n ] / apivot;
        }
        //
        //  A(I,J) becomes 0.
        //
        for ( i = 0; i < n; i++ ) {
            if ( i != j ) {
                factor = a [ i + j * n ];
                a [ i + j * n ] = 0.0;
                for ( k = j; k < n + rhs_num; k++ ) {
                    a [ i + k * n ] = a [ i + k * n ] - factor * a [ j + k * n ];
                }
            }
        }
    }

    return 0;
}


void Grid::numberSM2D(SMNumbering2D &nb)
{
    // 2D structural-mechanics NUMBERING pass: build the compact node-id map and
    // count emitted nodes/elements, recording each inside element's id against
    // its Delaunay edge in `smElemForEdge`. The matching emission lives in
    // `emitSM2D`; splitting them lets a coupled run number both domains before
    // either file is written. (Periodic mode emits boundary-crossing edges as
    // `latticeboundary2d`; see emitSM2D for the geometry.)

    if ( regionList.empty() || regionList[0] == nullptr ) {
        converter::error("give2DSMOutput: at least one #@rect region is required");
    }

    // Region 1 may be a #@rect (rectangular domain, supports periodic) or a
    // #@disk (circular domain, non-periodic). Node membership is flag-based
    // (set by the region's findOutsiders), so most of the writer is region
    // agnostic; `rect` is only used by the rect-specific element guard and the
    // periodic-boundary path below.
    const auto *rect = dynamic_cast< Rect * >( this->giveRegion(1) );
    const auto *disk = dynamic_cast< Disk * >( this->giveRegion(1) );
    if ( !rect && !disk ) {
        converter::error("give2DSMOutput: region 1 must be a #@rect or #@disk");
    }

    const bool periodic = ( periodicityFlag.giveSize() >= 2 ) &&
                          ( periodicityFlag.at(1) == 1 || periodicityFlag.at(2) == 1 );
    if ( periodic && !rect ) {
        converter::error("give2DSMOutput: periodic mode requires a #@rect region");
    }

    if ( couplingEnabled && !couplingDirichlet ) {
        HoleDisk *hole = nullptr;
        for ( auto *h : holeList ) {
            if ( h != nullptr && h->giveNumber() == couplingHoleId ) { hole = h; break; }
        }
        if ( hole == nullptr ) {
            converter::errorf("#@coupling hole %d: no matching #@holedisk", couplingHoleId);
        }
        std::vector< HoleDisk::RimCouplingEntry > rim;
        hole->computeRimCoupling(this, rim);
        double perim = 0., fx = 0., fy = 0.;
        for ( const auto &e : rim ) {
            perim += e.tributary;
            fx += e.tributary * e.dirX;
            fy += e.tributary * e.dirY;
        }
        printf("#@coupling hole %d: %d rim mechanical nodes; tributary sum = %.6g "
               "(2*pi*r = %.6g); force-direction sum = (%.3g, %.3g) [~0 expected]\n",
               couplingHoleId, (int) rim.size(), perim, 2. * M_PI * hole->giveRadius(), fx, fy);
    }

    const int nDelV = this->giveNumberOfDelaunayVertices();
    const int nDelL = this->giveNumberOfDelaunayLines();
    const double tol = this->giveTol();

    // Pre-pass: count emittable nodes and elements. A node is emittable if
    // it lies inside the rectangle (with `tol` margin); an edge is emittable
    // if both endpoints are inside AND its dual Voronoi segment is finite
    // (no qhull "at-infinity" marker). Build a compact node-id remap so the
    // emitted node ids form a contiguous 1..nNodesEmitted block.
    std::vector< int > nodeMap( nDelV + 1, 0 );
    int emittedNodes = 0;
    {
        for ( int i = 0; i < nDelV; ++i ) {
            // Node membership via the outsideFlag set by Region::findOutsiders
            // (0 = interior, 2 = on the domain boundary; 1 = outside, which now
            // also covers vertices inside a `delete` hole inclusion). Mirrors
            // give3DSMOutput so a single mechanism drives 2D and 3D membership.
            const int flag = this->giveDelaunayVertex(i + 1)->giveOutsideFlag();
            if ( flag == 0 || flag == 2 ) {
                nodeMap[ i + 1 ] = ++emittedNodes;
            }
        }
    }

    // In periodic mode, an outside Delaunay vertex is "addressable" via
    // its periodic partner. For the inside-vs-crossing classification of
    // a Delaunay edge:
    //   - both endpoints inside (nodeMap > 0): inside edge → lattice2D
    //   - one inside, one outside-but-with-partner: crossing → latticeboundary2d
    //   - one inside, one outside-no-partner: drop
    //   - both outside: drop
    auto delaunayHasPartner = [&]( int rawId ) {
        return periodic &&
               this->giveDelaunayVertex(rawId)->giveOutsideFlag() == 1 &&
               this->giveDelaunayVertex(rawId)->givePeriodicNode() != 0;
    };

    int emittedElems = 0;
    int emittedBoundaryElems = 0;
    // Element ids are assigned here, in the numbering pass (walk + selection are
    // identical to the emission loop below, so the id of each element equals its
    // emission `elemCounter`). Recording the inside-element id against its
    // Delaunay edge here — rather than during emission — makes smElemForEdge
    // available before any file is written, so a coupled SMTM run can number both
    // domains first and cross-reference in either direction.
    smElemForEdge.clear();
    {
        oofem::IntArray ep, cs;
        oofem::FloatArray cA(3), cB(3), vA(3), vB(3);
        for ( int i = 0; i < nDelL; ++i ) {
            this->giveDelaunayLine(i + 1)->giveLocalVertices(ep);
            const bool in1 = nodeMap[ ep.at(1) ] != 0;
            const bool in2 = nodeMap[ ep.at(2) ] != 0;
            const bool partner1 = !in1 && delaunayHasPartner(ep.at(1));
            const bool partner2 = !in2 && delaunayHasPartner(ep.at(2));
            const bool emitInside   = in1 && in2;
            const bool emitBoundary = ( in1 && partner2 ) || ( in2 && partner1 );
            if ( !emitInside && !emitBoundary ) continue;
            this->giveDelaunayLine(i + 1)->giveCrossSectionVertices(cs);
            if ( cs.giveSize() != 2 ) continue;
            if ( cs.at(1) == 0 || cs.at(2) == 0 ) continue;
            this->giveVoronoiVertex(cs.at(1))->giveCoordinates(vA);
            this->giveVoronoiVertex(cs.at(2))->giveCoordinates(vB);
            // Drop elements whose dual cross-section is entirely outside the
            // domain (rect or disk).
            if ( rect ) {
                if ( !rect->contains(vA.at(1), vA.at(2), tol) &&
                     !rect->contains(vB.at(1), vB.at(2), tol) ) continue;
            } else if ( disk ) {
                if ( !disk->contains(vA.at(1), vA.at(2), tol) &&
                     !disk->contains(vB.at(1), vB.at(2), tol) ) continue;
            }
            this->giveDelaunayVertex(ep.at(1))->giveCoordinates(cA);
            this->giveDelaunayVertex(ep.at(2))->giveCoordinates(cB);
            if ( notchDeletes(cA, cB) ) continue;
            ++emittedElems;
            if ( emitBoundary ) {
                ++emittedBoundaryElems;
            } else {
                smElemForEdge[ { std::min(ep.at(1), ep.at(2)),
                                 std::max(ep.at(1), ep.at(2)) } ] = emittedElems;
            }
        }
    }

    nb.nodeMap = std::move(nodeMap);
    nb.emittedNodes = emittedNodes;
    nb.emittedElems = emittedElems;
    nb.emittedBoundaryElems = emittedBoundaryElems;
    nb.periodic = periodic;
}


void Grid::emitSM2D(const SMNumbering2D &nb, const std::string &fileName)
{
    // 2D structural-mechanics EMISSION pass: write oofem.sm.in from a completed
    // SMNumbering2D. Element ids reproduce the numbering pass exactly (same walk
    // and selection), so `++elemCounter` below matches `smElemForEdge`. Reads any
    // TM cross-reference maps already populated (e.g. tmElemForEdge for the
    // distributed-Biot couplingflag, tmRimNodeForEdge for Neumann coupling).
    const auto *rect = dynamic_cast< Rect * >( this->giveRegion(1) );
    const auto *disk = dynamic_cast< Disk * >( this->giveRegion(1) );
    oofem::FloatArray bounds;
    this->giveRegion(1)->defineBoundaries(bounds);
    const int nDelV = this->giveNumberOfDelaunayVertices();
    const int nDelL = this->giveNumberOfDelaunayLines();
    const double tol = this->giveTol();
    const std::vector< int > &nodeMap = nb.nodeMap;
    const int emittedNodes = nb.emittedNodes;
    const int emittedElems = nb.emittedElems;
    const bool periodic = nb.periodic;
    auto delaunayHasPartner = [&]( int rawId ) {
        return periodic &&
               this->giveDelaunayVertex(rawId)->giveOutsideFlag() == 1 &&
               this->giveDelaunayVertex(rawId)->givePeriodicNode() != 0;
    };

    const int totalNodes = emittedNodes + ( periodic ? 1 : 0 );
    const int ctlNode = emittedNodes + 1;

    // #@CTL<id> placeholder substitution — translate raw Delaunay ids
    // through the compact `nodeMap` so the placeholders refer to the
    // ids the OOFEM input actually contains.
    std::vector< std::pair< std::string, int > > sortedCtlTokens;
    sortedCtlTokens.reserve(controlNodeIds.size());
    for ( const auto &kv : controlNodeIds ) {
        sortedCtlTokens.emplace_back("#@CTL" + std::to_string(kv.first), nodeMap[ kv.second ]);
    }
    std::sort(sortedCtlTokens.begin(), sortedCtlTokens.end(),
              [](const auto &a, const auto &b) { return a.first.size() > b.first.size(); });

    auto replaceAll = [](std::string &s, const std::string &needle, const std::string &replacement) {
        if ( needle.empty() ) return;
        size_t pos = 0;
        while ( ( pos = s.find(needle, pos) ) != std::string::npos ) {
            s.replace(pos, needle.size(), replacement);
            pos += replacement.size();
        }
    };

    // Hydro-mechanical coupling (#@coupling hole <id>) generated records,
    // spliced in at the {#@COUPLINGBC}/{#@COUPLINGSET} tokens. Rigid-body
    // restraint is the user's responsibility via #@controlvertex + sets in
    // control.in (no anchors are emitted here).
    std::string couplingBCRecords, couplingSetRecords;
    int couplingGenBC = 0, couplingGenSet = 0;

    auto substitute = [ & ](std::string &s) {
        if ( periodic ) {
            replaceAll(s, "#@CTLNODE", std::to_string(ctlNode));
        }
        for ( const auto &tok : sortedCtlTokens ) {
            replaceAll(s, tok.first, std::to_string(tok.second));
        }
        replaceAll(s, "{#@COUPLINGBC}", couplingBCRecords);
        replaceAll(s, "{#@COUPLINGSET}", couplingSetRecords);
    };

    if ( couplingEnabled && !couplingDirichlet ) {
        // The coupled boundary is a hole rim, referenced by id. (Dirichlet
        // inclusion coupling needs no SM-side records — it lives entirely in the
        // TM file as LatticeDirichletCoupling BCs.)
        HoleDisk *hole = nullptr;
        for ( auto *h : holeList ) {
            if ( h != nullptr && h->giveNumber() == couplingHoleId ) { hole = h; break; }
        }
        if ( hole == nullptr ) {
            converter::errorf("#@coupling hole %d: no matching #@holedisk / #@diskinclusion ... delete",
                              couplingHoleId);
        }
        // Base BC / set counts from control.in, so generated ids don't collide.
        int baseNbc = 0, baseNset = 0;
        {
            std::ifstream cf(controlFileName);
            std::string l;
            while ( std::getline(cf, l) ) {
                std::string s = l;
                size_t p = s.find_first_not_of(" \t");
                if ( p != std::string::npos ) s.erase(0, p);
                if ( s.rfind("ncrosssect", 0) == 0 ) {
                    std::istringstream is(s);
                    std::string tk, prev;
                    while ( is >> tk ) {
                        if ( prev == "nbc" ) baseNbc = std::stoi(tk);
                        else if ( prev == "nset" ) baseNset = std::stoi(tk);
                        prev = tk;
                    }
                    break;
                }
            }
        }

        std::vector< HoleDisk::RimCouplingEntry > rim;
        hole->computeRimCoupling(this, rim);
        std::ostringstream bcs, sets;
        int bId = baseNbc, sId = baseNset;
        for ( const auto &e : rim ) {
            const int nid = nodeMap[ e.delaunayVertex ];
            if ( nid == 0 ) continue;
            if ( couplingNeumann ) {
                // Transport-driven coupling: one LatticeNeumannCoupling per rim
                // mechanical node, reading P_f from the TM rim nodes of its
                // incident rim edges (looked up via the shared tmRimNodeForEdge
                // map). f = P_f * distance * radial-direction (the BC computes
                // the sm-tm distance at run time, so the per-edge half-lengths
                // recover the tributary automatically).
                std::vector< int > tmIds;
                for ( int nb : e.neighbourVertices ) {
                    const int va = std::min(e.delaunayVertex, nb), vb = std::max(e.delaunayVertex, nb);
                    auto it = tmRimNodeForEdge.find( { va, vb } );
                    if ( it != tmRimNodeForEdge.end() ) tmIds.push_back(it->second);
                }
                if ( tmIds.empty() ) continue;
                ++bId;
                bcs << "LatticeNeumannCoupling " << bId << " loadTimeFunction " << couplingLtf
                    << " smnodes " << tmIds.size();
                for ( size_t q = 0; q < tmIds.size(); ++q ) bcs << " " << nid;
                bcs << " tmnodes " << tmIds.size();
                for ( int t : tmIds ) bcs << " " << t;
                // Inward radial direction: f = P_f * distance * direction, and
                // P_f is the fluid pressure as a stress (compression negative),
                // so an inward direction yields the outward push on the wall.
                bcs << " direction 3 " << std::scientific << ( -e.dirX ) << " " << ( -e.dirY ) << " 0.\n";
            } else {
                // Direct-pressure elastic check (3a): outward radial NodalLoad
                // f = pressure * tributary * radial, one load + single-node set.
                const double fx = couplingPressure * e.tributary * e.dirX;
                const double fy = couplingPressure * e.tributary * e.dirY;
                ++bId; ++sId;
                sets << "Set " << sId << " nodes 1 " << nid << "\n";
                bcs << "NodalLoad " << bId << " loadTimeFunction " << couplingLtf
                    << " dofs 3 1 2 6 components 3 " << std::scientific
                    << fx << " " << fy << " 0. set " << sId << "\n";
            }
        }
        couplingBCRecords = bcs.str();
        couplingSetRecords = sets.str();
        couplingGenBC = bId - baseNbc;
        couplingGenSet = sId - baseNset;
    }

    std::ifstream ctrl(controlFileName);
    std::ofstream out(fileName);
    if ( !ctrl ) {
        converter::error("give2DSMOutput: Cannot open control file");
    }
    if ( !out ) {
        converter::error("give2DSMOutput: Cannot open output file");
    }

    std::string line;
    bool injected = false;

    while ( std::getline(ctrl, line) ) {
        std::string t = line;
        size_t pos = t.find_first_not_of(" \t");
        if ( pos != std::string::npos ) {
            t.erase(0, pos);
        } else {
            t.clear();
        }

        if ( !injected && t.rfind("ncrosssect", 0) == 0 ) {
            std::istringstream iss(t);
            std::string token;
            out << "ndofman " << totalNodes
                << " nelem " << emittedElems << " ";
            bool sawNset = false;
            while ( iss >> token ) {
                if ( couplingEnabled && token == "nbc" ) {
                    std::string v; iss >> v;
                    out << "nbc " << ( std::stoi(v) + couplingGenBC ) << " ";
                } else if ( couplingEnabled && token == "nset" ) {
                    std::string v; iss >> v;
                    sawNset = true;
                    out << "nset " << ( std::stoi(v) + couplingGenSet ) << " ";
                } else {
                    out << token << " ";
                }
            }
            if ( couplingEnabled && !sawNset && couplingGenSet > 0 ) {
                out << "nset " << couplingGenSet << " ";
            }
            out << "\n";

            // Delaunay vertices → 2D nodes (compact ids via `nodeMap`).
            oofem::FloatArray coords(3);
            // 2D lattice nodes carry DOFs {D_u=1, D_v=2, R_w=6}.
            const oofem::IntArray latticeDofIds = { 1, 2, 6 };
            for ( int i = 0; i < nDelV; i++ ) {
                if ( nodeMap[ i + 1 ] == 0 ) continue;
                this->giveDelaunayVertex(i + 1)->giveCoordinates(coords);

                // Match against #@slaveside specs (axis must be in-plane for 2D).
                // Skip every named control vertex — they stay as regular masters
                // regardless of which face they sit on.
                bool isAnyControlVertex = false;
                for ( const auto &kv : controlNodeIds ) {
                    if ( kv.second == i + 1 ) { isAnyControlVertex = true; break; }
                }
                const SlaveSideSpec *ssMatch = nullptr;
                if ( !isAnyControlVertex ) {
                    for ( const auto &ss : slaveSideSpecs ) {
                        if ( ss.axis < 1 || ss.axis > 2 ) continue;
                        const double faceCoord = ss.sideMax ? bounds.at(2 * ss.axis)
                                                            : bounds.at(2 * ss.axis - 1);
                        if ( std::abs(coords.at(ss.axis) - faceCoord) >= tol ) continue;
                        if ( controlNodeIds.find(ss.masterCtlId) == controlNodeIds.end() ) continue;
                        ssMatch = &ss;
                        break;
                    }
                }

                out << "node " << nodeMap[ i + 1 ]
                    << " coords 2 " << std::scientific
                    << coords.at(1) << " " << coords.at(2);
                if ( ssMatch ) {
                    auto it = controlNodeIds.find(ssMatch->masterCtlId);
                    const int masterNid = nodeMap[ it->second ];
                    out << " dofidmask 3 1 2 6 doftype 3";
                    for ( int k = 1; k <= 3; ++k ) {
                        out << " " << ( ssMatch->slavedDofs.contains(latticeDofIds.at(k)) ? 1 : 0 );
                    }
                    out << " mastermask 3";
                    for ( int k = 1; k <= 3; ++k ) {
                        out << " " << ( ssMatch->slavedDofs.contains(latticeDofIds.at(k)) ? masterNid : 0 );
                    }
                }
                // #@nodebc tagging — applies to plain (non-slaved) nodes only.
                // Mixing `bc` with `mastermask` is ill-defined in OOFEM, so a
                // node selected by both is reported via slaveside and skipped
                // by the BC tagger.
                if ( !ssMatch && !nodeBCSpecs.empty() ) {
                    std::vector< int > bcIds;
                    for ( const auto &nb : nodeBCSpecs ) {
                        if ( nb.axis < 1 || nb.axis > 2 ) continue;
                        const double faceCoord = nb.sideMax ? bounds.at(2 * nb.axis)
                                                            : bounds.at(2 * nb.axis - 1);
                        if ( std::abs(coords.at(nb.axis) - faceCoord) < tol ) {
                            bcIds.push_back(nb.bcId);
                        }
                    }
                    if ( !bcIds.empty() ) {
                        out << " bc " << bcIds.size();
                        for ( int id : bcIds ) out << " " << id;
                    }
                }
                out << "\n";
            }

            // Periodic control node — coords are the specimen dimensions
            // (Lattice2dBoundary reads them from giveNode(3)). DOFs 31/32/42
            // hold the macro strains Exx, Eyy, Gxy.
            if ( periodic ) {
                const double specX = bounds.at(2) - bounds.at(1);
                const double specY = bounds.at(4) - bounds.at(3);
                out << "node " << ctlNode << " coords 2 " << std::scientific
                    << specX << " " << specY
                    << " dofidmask 3 31 32 42\n";
            }

            // Delaunay edges → lattice2D / latticeboundary2d elements.
            // Material resolution and width / gpCoords computation are
            // identical to the non-periodic path — only the node references
            // and element type change for periodic-crossing edges.
            oofem::IntArray endpoints, crossSectionNodes;
            oofem::FloatArray cA(3), cB(3), vA(3), vB(3);
            int elemCounter = 0;
            for ( int i = 0; i < nDelL; ++i ) {
                this->giveDelaunayLine(i + 1)->giveLocalVertices(endpoints);
                const bool in1 = nodeMap[ endpoints.at(1) ] != 0;
                const bool in2 = nodeMap[ endpoints.at(2) ] != 0;
                const bool partner1 = !in1 && delaunayHasPartner(endpoints.at(1));
                const bool partner2 = !in2 && delaunayHasPartner(endpoints.at(2));
                const bool emitInside   = in1 && in2;
                const bool emitBoundary = ( in1 && partner2 ) || ( in2 && partner1 );
                if ( !emitInside && !emitBoundary ) continue;

                this->giveDelaunayLine(i + 1)->giveCrossSectionVertices(crossSectionNodes);
                if ( crossSectionNodes.giveSize() != 2 ) continue;
                if ( crossSectionNodes.at(1) == 0 || crossSectionNodes.at(2) == 0 ) continue;

                this->giveVoronoiVertex(crossSectionNodes.at(1))->giveCoordinates(vA);
                this->giveVoronoiVertex(crossSectionNodes.at(2))->giveCoordinates(vB);
                // Drop elements whose dual cross-section is entirely outside the
                // domain (rect or disk).
                if ( rect ) {
                    if ( !rect->contains(vA.at(1), vA.at(2), tol) &&
                         !rect->contains(vB.at(1), vB.at(2), tol) ) continue;
                } else if ( disk ) {
                    if ( !disk->contains(vA.at(1), vA.at(2), tol) &&
                         !disk->contains(vB.at(1), vB.at(2), tol) ) continue;
                }

                this->giveDelaunayVertex(endpoints.at(1))->giveCoordinates(cA);
                this->giveDelaunayVertex(endpoints.at(2))->giveCoordinates(cB);
                if ( notchDeletes(cA, cB) ) continue;

                const double dvx = vA.at(1) - vB.at(1);
                const double dvy = vA.at(2) - vB.at(2);
                const double width = std::sqrt(dvx * dvx + dvy * dvy);
                const double gx = 0.5 * ( cA.at(1) + cB.at(1) );
                const double gy = 0.5 * ( cA.at(2) + cB.at(2) );

                int mat = resolveNotchMaterial(cA, cB, 1);
                mat = resolveInclusionMaterial(cA, cB, mat);

                if ( emitBoundary ) {
                    int n1, n2, location;
                    int partnerId;
                    if ( in1 ) {
                        partnerId = this->giveDelaunayVertex(endpoints.at(2))->givePeriodicNode();
                        if ( partnerId < 1 || partnerId > nDelV ) {
                            std::fprintf(stderr, "BUG: partner %d out of range (max %d) for outside vertex %d\n",
                                         partnerId, nDelV, endpoints.at(2));
                            continue;
                        }
                        n1 = nodeMap[ endpoints.at(1) ];
                        n2 = nodeMap[ partnerId ];
                        location = this->giveDelaunayVertex(endpoints.at(2))->giveLocation();
                    } else {
                        partnerId = this->giveDelaunayVertex(endpoints.at(1))->givePeriodicNode();
                        if ( partnerId < 1 || partnerId > nDelV ) {
                            std::fprintf(stderr, "BUG: partner %d out of range (max %d) for outside vertex %d\n",
                                         partnerId, nDelV, endpoints.at(1));
                            continue;
                        }
                        // Lattice2dBoundary always shifts node(2) by switches·specDim.
                        // node(2) must therefore be the partner of the outside ghost
                        // (the inside vertex on the *opposite* side of the cell). Keep
                        // node(1) as the inside endpoint of this Delaunay edge.
                        n1 = nodeMap[ endpoints.at(2) ];
                        n2 = nodeMap[ partnerId ];
                        location = this->giveDelaunayVertex(endpoints.at(1))->giveLocation();
                    }
                    if ( n1 == 0 || n2 == 0 ) {
                        std::fprintf(stderr, "BUG: emit boundary line with n1=%d n2=%d (partner=%d)\n",
                                     n1, n2, partnerId);
                        continue;
                    }
                    out << "latticeboundary2d " << ++elemCounter
                        << " nodes 3 " << n1 << " " << n2 << " " << ctlNode
                        << " crossSect " << mat << " mat " << mat
                        << " gpCoords 2 " << gx << " " << gy
                        << " width " << width
                        << " thick " << latticeThickness
                        << " location " << location
                        << "\n";
                } else {
                    out << "lattice2D " << ++elemCounter
                        << " nodes 2 " << nodeMap[ endpoints.at(1) ]
                        << " " << nodeMap[ endpoints.at(2) ]
                        << " crossSect " << mat << " mat " << mat
                        << " gpCoords 2 " << gx << " " << gy
                        << " width " << width
                        << " thick " << latticeThickness;
                    // smElemForEdge for this inside element was recorded in the
                    // numbering pre-pass above (id == elemCounter here).
                    if ( emitCouplingFlag ) {
                        // Link this SM element to its dual TM element so the
                        // material can read the pore pressure (distributed Biot
                        // coupling). lattice2d takes a single couplingnumber.
                        const int eva = std::min(endpoints.at(1), endpoints.at(2));
                        const int evb = std::max(endpoints.at(1), endpoints.at(2));
                        auto it = tmElemForEdge.find( { eva, evb } );
                        out << " couplingflag 1 couplingnumber "
                            << ( ( it != tmElemForEdge.end() ) ? it->second : 0 );
                    }
                    // Per-material body load (#@bodyload <mat> <bc>), e.g. the
                    // eigendisplacement on the ITZ elements.
                    auto blIt = bodyloadByMaterial.find(mat);
                    if ( blIt != bodyloadByMaterial.end() ) {
                        out << " bodyloads 1 " << blIt->second;
                    }
                    out << "\n";
                }
            }
            injected = true;
            continue;
        }

        if ( !isConverterDirective(t) ) {
            substitute(line);
            out << line << "\n";
        }
    }
}


void Grid::give2DSMOutput(const std::string &fileName)
{
    // Standalone 2D SM writer (#@grid 2dSM): number then emit. The combined
    // 2dSMTM run instead numbers both domains up front (see give2DSMTMOutput).
    SMNumbering2D nb;
    numberSM2D(nb);
    emitSM2D(nb, fileName);
}


void Grid::project2DVoronoiVerticesToNotches()
{
    // 2D twin of project3DVoronoiVerticesToNotches.
    // Snap the outside endpoint of every crossing Voronoi edge out of
    // delete-mode notch voids onto the nearest notch face, and record which
    // Voronoi vertices were originally inside a deleting notch (used by the TM
    // emitter). The domain boundary itself (rect/disk) is handled by the region
    // in findOutsiders (Rect::projectVoronoiToBoundary / Disk::modifyVoronoi-
    // CrossSection) — the original generator/converter design.
    const int nVorV = this->giveNumberOfVoronoiVertices();
    voronoiOrigInsideDeletingNotch.assign( nVorV + 1, 0 );

    bool anyDeleting = false;
    for ( const auto &n : notchSpecs ) {
        if ( n.deleteFlag ) { anyDeleting = true; break; }
    }
    if ( !anyDeleting ) {
        return;
    }

    const double tol = this->giveTol();
    auto insideNotch = [&]( const oofem::FloatArray &c, const NotchSpec &n ) {
        return c.at(1) > n.xmin + tol && c.at(1) < n.xmax - tol &&
               c.at(2) > n.ymin + tol && c.at(2) < n.ymax - tol;
    };
    auto insideAnyDeletingNotch = [&]( const oofem::FloatArray &c ) {
        for ( const auto &n : notchSpecs ) {
            if ( !n.deleteFlag ) continue;
            if ( insideNotch(c, n) ) return true;
        }
        return false;
    };
    auto snapOutOfNotch = [&]( oofem::FloatArray &c, const NotchSpec &n ) {
        const double dxL = c.at(1) - n.xmin;
        const double dxR = n.xmax - c.at(1);
        const double dyB = c.at(2) - n.ymin;
        const double dyT = n.ymax - c.at(2);
        double minDist = dxL;
        int which = 0;
        if ( dxR < minDist ) { minDist = dxR; which = 1; }
        if ( dyB < minDist ) { minDist = dyB; which = 2; }
        if ( dyT < minDist ) { minDist = dyT; which = 3; }
        switch ( which ) {
        case 0: c.at(1) = n.xmin; break;
        case 1: c.at(1) = n.xmax; break;
        case 2: c.at(2) = n.ymin; break;
        case 3: c.at(2) = n.ymax; break;
        }
    };

    const int nVorL = this->giveNumberOfVoronoiLines();

    // Classify on the *original* qhull coordinates; project only after.
    std::vector< oofem::FloatArray > origCoords( nVorV + 1 );
    std::vector< int > vertClass( nVorV + 1, 0 );  // 0=not-in-notch, 2=inside-notch
    for ( int i = 1; i <= nVorV; ++i ) {
        oofem::FloatArray c(3);
        this->giveVoronoiVertex(i)->giveCoordinates(c);
        origCoords[i] = c;
        if ( insideAnyDeletingNotch(c) ) {
            vertClass[i] = 2;
            voronoiOrigInsideDeletingNotch[ i ] = 1;
        }
    }

    std::vector< char > projectOutOfNotch( nVorV + 1, 0 );
    oofem::IntArray ep;
    for ( int i = 1; i <= nVorL; ++i ) {
        this->giveVoronoiLine(i)->giveLocalVertices(ep);
        if ( ep.giveSize() != 2 ) continue;
        const int a = ep.at(1), b = ep.at(2);
        if ( a == 0 || b == 0 ) continue;   // qhull at-infinity marker
        const int ca = vertClass[a], cb = vertClass[b];
        if ( ca == 0 && cb == 2 ) projectOutOfNotch[b] = 1;
        else if ( ca == 2 && cb == 0 ) projectOutOfNotch[a] = 1;
    }

    for ( int i = 1; i <= nVorV; ++i ) {
        if ( !projectOutOfNotch[i] ) continue;
        oofem::FloatArray c = origCoords[i];
        for ( const auto &n : notchSpecs ) {
            if ( !n.deleteFlag ) continue;
            if ( insideNotch(origCoords[i], n) ) {
                snapOutOfNotch(c, n);
                break;
            }
        }
        this->giveVoronoiVertex(i)->setCoordinates(c);
    }
}


void Grid::project3DVoronoiVerticesToNotches()
{
    // Only delete-mode notches participate in projection — see the
    // matching note in `project2DVoronoiVerticesToBoundaries`. A
    // material-mode notch is a pure material override; the generator
    // hasn't placed surface vertices, so projecting Voronoi vertices for
    // it would distort cross-section polygons without a coherent
    // boundary.
    bool anyDeleting = false;
    for ( const auto &n : notchSpecs ) {
        if ( n.deleteFlag ) { anyDeleting = true; break; }
    }
    if ( !anyDeleting ) return;

    const double tol = this->giveTol();

    auto insideNotch = [&]( const oofem::FloatArray &c, const NotchSpec &n ) {
        return c.at(1) > n.xmin + tol && c.at(1) < n.xmax - tol &&
               c.at(2) > n.ymin + tol && c.at(2) < n.ymax - tol &&
               c.at(3) > n.zmin + tol && c.at(3) < n.zmax - tol;
    };
    auto insideAnyDeletingNotch = [&]( const oofem::FloatArray &c ) {
        for ( const auto &n : notchSpecs ) {
            if ( !n.deleteFlag ) continue;
            if ( insideNotch(c, n) ) return true;
        }
        return false;
    };
    auto snapOutOfNotch = [&]( oofem::FloatArray &c, const NotchSpec &n ) {
        const double dxL = c.at(1) - n.xmin;
        const double dxR = n.xmax - c.at(1);
        const double dyB = c.at(2) - n.ymin;
        const double dyT = n.ymax - c.at(2);
        const double dzD = c.at(3) - n.zmin;
        const double dzU = n.zmax - c.at(3);
        double minDist = dxL;
        int which = 0;
        if ( dxR < minDist ) { minDist = dxR; which = 1; }
        if ( dyB < minDist ) { minDist = dyB; which = 2; }
        if ( dyT < minDist ) { minDist = dyT; which = 3; }
        if ( dzD < minDist ) { minDist = dzD; which = 4; }
        if ( dzU < minDist ) { minDist = dzU; which = 5; }
        switch ( which ) {
        case 0: c.at(1) = n.xmin; break;
        case 1: c.at(1) = n.xmax; break;
        case 2: c.at(2) = n.ymin; break;
        case 3: c.at(2) = n.ymax; break;
        case 4: c.at(3) = n.zmin; break;
        case 5: c.at(3) = n.zmax; break;
        }
    };

    const int nVorV = this->giveNumberOfVoronoiVertices();
    const int nVorL = this->giveNumberOfVoronoiLines();

    // Pre-pass: classify each Voronoi vertex (inside-notch / not). Also
    // record the "originally inside any delete-mode notch" flag for later
    // use by the TM emitter.
    voronoiOrigInsideDeletingNotch.assign( nVorV + 1, 0 );
    std::vector< oofem::FloatArray > origCoords( nVorV + 1 );
    std::vector< char > insideNotchFlag( nVorV + 1, 0 );
    for ( int i = 1; i <= nVorV; ++i ) {
        oofem::FloatArray c(3);
        this->giveVoronoiVertex(i)->giveCoordinates(c);
        origCoords[i] = c;
        if ( insideAnyDeletingNotch(c) ) {
            insideNotchFlag[i] = 1;
            voronoiOrigInsideDeletingNotch[ i ] = 1;
        }
    }

    // Mark inside-notch endpoints of crossing Voronoi edges for projection.
    std::vector< char > projectOutOfNotch( nVorV + 1, 0 );
    oofem::IntArray ep;
    for ( int i = 1; i <= nVorL; ++i ) {
        this->giveVoronoiLine(i)->giveLocalVertices(ep);
        if ( ep.giveSize() != 2 ) continue;
        const int a = ep.at(1), b = ep.at(2);
        if ( a == 0 || b == 0 ) continue;   // qhull at-infinity marker
        const int ia = insideNotchFlag[a], ib = insideNotchFlag[b];
        if ( ia && !ib ) projectOutOfNotch[a] = 1;
        else if ( !ia && ib ) projectOutOfNotch[b] = 1;
    }

    // Apply projections.
    for ( int i = 1; i <= nVorV; ++i ) {
        if ( !projectOutOfNotch[i] ) continue;
        oofem::FloatArray c = origCoords[i];
        for ( const auto &n : notchSpecs ) {
            if ( !n.deleteFlag ) continue;
            if ( insideNotch(origCoords[i], n) ) {
                snapOutOfNotch(c, n);
                break;
            }
        }
        this->giveVoronoiVertex(i)->setCoordinates(c);
    }
}


void Grid::numberTM2D(TMNumbering2D &nb)
{
    // 2D mass-transport NUMBERING pass (counterpart of numberSM2D). Builds the
    // interior + boundary node maps, counts emitted nodes/elements, and records
    // tmRimNodeForEdge + tmElemForEdge so a coupled run can cross-reference
    // before any file is written. Emission lives in emitTM2D.
    // Stage 8 — 2D mass-transport variant of `give2DSMOutput`. Iterates
    // Voronoi lines instead of Delaunay; element nodes are Voronoi
    // vertices, cross-section width is the length of the dual Delaunay
    // edge. Geometry handling mirrors the SM path: pre-pass counts
    // emittable nodes/elements with a compact id remap; non-periodic
    // only (periodicity comes in Stage 9).
    //
    // Notch + inclusion resolution mirrors SM via duality. For a TM
    // element (Voronoi edge), its cross-section is the dual Delaunay
    // edge — the same edge that a SM `lattice2D` element would represent
    // were the dual mesh emitted. So we delete / reassign material on a
    // TM element using the SAME midpoint test, applied to the Delaunay
    // cross-section endpoints. A `#@notch ... delete` box that removes
    // an SM element therefore also removes the corresponding TM element.
    //
    // Geometric note: when a TM element's dual Delaunay edge straddles
    // the notch surface (one endpoint inside, one outside the notch), a
    // strict implementation would project the cross-section onto the
    // notch surface and use only the exterior portion as the transport
    // width. That projection / clipping is not yet implemented (same
    // limitation as the SM Voronoi-edge clipping at the rectangle
    // boundary). For now the dual-edge length is used as-is, and the
    // midpoint test decides delete-or-keep without partial overlap.

    if ( regionList.empty() || regionList[0] == nullptr ) {
        converter::error("give2DTMOutput: at least one #@rect region is required");
    }
    // Region 1 is a #@rect or a #@disk (circular domain). The transport writer
    // is region-agnostic except for three geometric predicates below.
    const auto *rect = dynamic_cast< Rect * >( this->giveRegion(1) );
    const auto *disk = dynamic_cast< Disk * >( this->giveRegion(1) );
    if ( !rect && !disk ) {
        converter::error("give2DTMOutput: region 1 must be a #@rect or #@disk");
    }

    const int nVorV = this->giveNumberOfVoronoiVertices();
    const int nVorL = this->giveNumberOfVoronoiLines();
    const double tol = this->giveTol();

    double xmin = 0., ymin = 0., xmax = 0., ymax = 0.;
    if ( rect ) {
        const auto &rectBox = rect->giveBox();
        xmin = rectBox.at(1); ymin = rectBox.at(2);
        xmax = rectBox.at(3); ymax = rectBox.at(4);
    }
    double dcx = 0., dcy = 0., drad = 0., dinner = 0.;
    if ( disk ) {
        dcx = disk->giveCentre().at(1);
        dcy = disk->giveCentre().at(2);
        drad = disk->giveRadius();
    }

    auto strictlyInside = [&](const oofem::FloatArray &c) {
        // A #@holedisk void is outside the domain — its interior and rim are not
        // interior transport nodes (the rim nodes are emitted by the boundary pass).
        if ( this->isInsideDeleteHole(c.at(1), c.at(2)) ||
             this->onDeleteHoleRim(c.at(1), c.at(2), tol) ) {
            return false;
        }
        if ( rect ) {
            return c.at(1) > xmin + tol && c.at(1) < xmax - tol &&
                   c.at(2) > ymin + tol && c.at(2) < ymax - tol;
        }
        const double d = std::sqrt(( c.at(1) - dcx ) * ( c.at(1) - dcx ) + ( c.at(2) - dcy ) * ( c.at(2) - dcy ) );
        return d < drad - tol;
    };
    auto onRectBoundary = [&](const oofem::FloatArray &c) {
        if ( this->onDeleteHoleRim(c.at(1), c.at(2), tol) ) {
            return true;
        }
        if ( rect ) {
            return ( std::abs(c.at(1) - xmin) < tol || std::abs(c.at(1) - xmax) < tol ||
                     std::abs(c.at(2) - ymin) < tol || std::abs(c.at(2) - ymax) < tol ) &&
                   c.at(1) > xmin - tol && c.at(1) < xmax + tol &&
                   c.at(2) > ymin - tol && c.at(2) < ymax + tol;
        }
        const double d = std::sqrt(( c.at(1) - dcx ) * ( c.at(1) - dcx ) + ( c.at(2) - dcy ) * ( c.at(2) - dcy ) );
        return std::abs(d - drad) < tol;
    };
    // Boundary transport-node position for a crossing edge whose dual Delaunay
    // endpoints lie on the boundary: the dual-edge midpoint, projected radially
    // onto the circle for a disk (a chord midpoint is otherwise off the circle).
    auto boundaryNodeCoord = [&](const oofem::FloatArray &dA, const oofem::FloatArray &dB) {
        oofem::FloatArray m(3);
        m.at(1) = 0.5 * ( dA.at(1) + dB.at(1) );
        m.at(2) = 0.5 * ( dA.at(2) + dB.at(2) );
        // Hole rim edge: both Delaunay endpoints on the same #@holedisk circle →
        // the hole projects the chord midpoint radially onto its circle.
        for ( const auto *h : holeList ) {
            if ( h != nullptr && h->boundaryNodeCoord(dA, dB, tol, m) ) {
                return m;
            }
        }
        if ( disk ) {
            const double ex = m.at(1) - dcx, ey = m.at(2) - dcy;
            const double d = std::sqrt(ex * ex + ey * ey);
            if ( d > 0. ) {
                m.at(1) = dcx + drad / d * ex;
                m.at(2) = dcy + drad / d * ey;
            }
        }
        return m;
    };

    // Pre-pass 1: interior Voronoi vertices (strictly inside the rect; excludes
    // boundary-band vertices, including those that `project2DVoronoiVerticesToBoundaries`
    // axis-clamped onto a rect face — those would be misplaced as TM nodes).
    std::vector< int > nodeMap( nVorV + 1, 0 );
    int emittedNodes = 0;
    {
        oofem::FloatArray c(3);
        for ( int i = 0; i < nVorV; ++i ) {
            this->giveVoronoiVertex(i + 1)->giveCoordinates(c);
            if ( strictlyInside(c) ) {
                nodeMap[ i + 1 ] = ++emittedNodes;
            }
        }
    }

    // Pre-pass 2: boundary Voronoi rays. Restores the Triangle-era behaviour:
    // for every crossing Voronoi edge (one endpoint interior, the other
    // either qhull's at-infinity marker or any non-interior vertex), allocate
    // a per-edge boundary node at the *midpoint of the dual Delaunay edge*.
    // Because the dual is a convex-hull Delaunay edge with both endpoints on
    // the rect (`#@rect` seeds nodes there), the midpoint lies on-boundary by
    // construction and the truncated Voronoi edge meets the face at right
    // angles — the perpendicular bisector property of the Voronoi/Delaunay
    // duality. Per-edge allocation (not per-shared-vertex) ensures every
    // crossing edge gets its own perpendicular foot, even when several rays
    // emanate from the same outside circumcenter.
    std::vector< int > boundaryNodeForLine( nVorL + 1, 0 );
    std::vector< oofem::FloatArray > boundaryNodeCoords;  // 1-indexed by sequential alloc

    // Hydro-mechanical coupling (combined 2dSMTM run): hand the rim transport
    // node ids over to the SM writer via tmRimNodeForEdge, and remember which
    // boundary nodes sit on the coupled hole rim so they can be tagged with the
    // prescribed-pressure BC below.
    tmRimNodeForEdge.clear();
    tmElemForEdge.clear();
    HoleDisk *couplingHole = nullptr;
    if ( couplingNeumann ) {
        for ( auto *h : holeList ) {
            if ( h != nullptr && h->giveNumber() == couplingHoleId ) { couplingHole = h; break; }
        }
    }
    std::vector< char > boundaryNodeIsCoupledRim( nVorL + 1, 0 );

    int emittedElems = 0;
    {
        oofem::IntArray ep, cs;
        oofem::FloatArray dA(3), dB(3);
        for ( int i = 0; i < nVorL; ++i ) {
            this->giveVoronoiLine(i + 1)->giveLocalVertices(ep);
            if ( ep.giveSize() != 2 ) continue;
            const int a = ep.at(1), b = ep.at(2);
            const bool inA = ( a != 0 && nodeMap[ a ] != 0 );
            const bool inB = ( b != 0 && nodeMap[ b ] != 0 );

            // Drop TM elements *entirely* inside a delete-mode notch
            // (must mirror the emission loop).
            if ( a != 0 && b != 0 &&
                 wasVoronoiOriginallyInsideDeletingNotch(a) &&
                 wasVoronoiOriginallyInsideDeletingNotch(b) ) continue;

            if ( inA && inB ) {
                ++emittedElems;
                // Record interior element id against its dual Delaunay edge
                // (id == emission elemCounter: same walk + selection). Moving
                // tmElemForEdge here, into the numbering pass, lets the SM writer
                // read it before its own emission in a coupled run.
                this->giveVoronoiLine(i + 1)->giveCrossSectionVertices(cs);
                if ( cs.giveSize() == 2 ) {
                    tmElemForEdge[ { std::min(cs.at(1), cs.at(2)),
                                     std::max(cs.at(1), cs.at(2)) } ] = emittedElems;
                }
                continue;
            }
            if ( !inA && !inB ) continue;

            // Crossing edge: check whether the dual Delaunay edge sits on
            // the rect boundary. If yes, allocate a per-edge boundary node
            // at the midpoint and count one more element.
            this->giveVoronoiLine(i + 1)->giveCrossSectionVertices(cs);
            if ( cs.giveSize() != 2 ) continue;
            this->giveDelaunayVertex(cs.at(1))->giveCoordinates(dA);
            this->giveDelaunayVertex(cs.at(2))->giveCoordinates(dB);
            if ( !onRectBoundary(dA) || !onRectBoundary(dB) ) continue;

            const oofem::FloatArray mid = boundaryNodeCoord(dA, dB);
            boundaryNodeForLine[ i + 1 ] = ++emittedNodes;
            boundaryNodeCoords.push_back(mid);
            ++emittedElems;

            // Record rim edge -> TM node id for the SM coupling pass, keyed by
            // the sorted global Delaunay-vertex pair (shared by both writers).
            const int va = std::min(cs.at(1), cs.at(2)), vb = std::max(cs.at(1), cs.at(2));
            tmRimNodeForEdge[ { va, vb } ] = emittedNodes;
            tmElemForEdge[ { va, vb } ] = emittedElems;
            if ( couplingHole != nullptr &&
                 couplingHole->onRim(dA.at(1), dA.at(2), tol) &&
                 couplingHole->onRim(dB.at(1), dB.at(2), tol) ) {
                boundaryNodeIsCoupledRim[ i + 1 ] = 1;
            }
        }
    }

    nb.nodeMap = std::move(nodeMap);
    nb.boundaryNodeForLine = std::move(boundaryNodeForLine);
    nb.boundaryNodeCoords = std::move(boundaryNodeCoords);
    nb.boundaryNodeIsCoupledRim = std::move(boundaryNodeIsCoupledRim);
    nb.emittedNodes = emittedNodes;
    nb.emittedElems = emittedElems;
}


void Grid::emitTM2D(const TMNumbering2D &nb, const std::string &fileName)
{
    // 2D mass-transport EMISSION pass: write oofem.tm.in from a completed
    // TMNumbering2D. Element ids reproduce the numbering pass exactly. Reads
    // smElemForEdge in the Dirichlet coupling pre-pass below.
    const auto *disk = dynamic_cast< Disk * >( this->giveRegion(1) );
    const int nVorV = this->giveNumberOfVoronoiVertices();
    const int nVorL = this->giveNumberOfVoronoiLines();
    const double tol = this->giveTol();
    double dcx = 0., dcy = 0., drad = 0.;
    if ( disk ) {
        dcx = disk->giveCentre().at(1);
        dcy = disk->giveCentre().at(2);
        drad = disk->giveRadius();
    }
    // Same boundary-node projection used during numbering (needed for the
    // crossing-element gauss point / node coords during emission).
    auto boundaryNodeCoord = [&](const oofem::FloatArray &dA, const oofem::FloatArray &dB) {
        oofem::FloatArray m(3);
        m.at(1) = 0.5 * ( dA.at(1) + dB.at(1) );
        m.at(2) = 0.5 * ( dA.at(2) + dB.at(2) );
        for ( const auto *h : holeList ) {
            if ( h != nullptr && h->boundaryNodeCoord(dA, dB, tol, m) ) {
                return m;
            }
        }
        if ( disk ) {
            const double ex = m.at(1) - dcx, ey = m.at(2) - dcy;
            const double d = std::sqrt(ex * ex + ey * ey);
            if ( d > 0. ) {
                m.at(1) = dcx + drad / d * ex;
                m.at(2) = dcy + drad / d * ey;
            }
        }
        return m;
    };
    const std::vector< int > &nodeMap = nb.nodeMap;
    const int emittedNodes = nb.emittedNodes;
    const int emittedElems = nb.emittedElems;
    const std::vector< int > &boundaryNodeForLine = nb.boundaryNodeForLine;
    const std::vector< oofem::FloatArray > &boundaryNodeCoords = nb.boundaryNodeCoords;
    const std::vector< char > &boundaryNodeIsCoupledRim = nb.boundaryNodeIsCoupledRim;

    // Displacement-driven (Dirichlet) coupling pre-pass. For each radial ITZ
    // structural element of #@diskinclusion <couplingInclusionId> (a Delaunay
    // edge straddling the inclusion circle), its dual Voronoi edge is a transport
    // element whose two midline Voronoi-vertex nodes receive the pore pressure.
    // Each midline transport node thus collects the (≈2) flanking radial ITZ
    // structural elements that drive it. Requires SM written first so
    // smElemForEdge is populated (see give2DSMTMOutput's dirichlet branch).
    std::map< int, std::vector< int > > dirichletNodeElems;  // TM node id → driving SM element ids
    int dirichletBcIdBase = 0;   // coupling BC ids start at base+1 (template's nbc)
    int dirichletSetIdBase = 0;  // coupling Set ids start at base+1 (template's nset)
    if ( couplingDirichlet ) {
        const SphereInclusionSpec *incl = nullptr;
        for ( const auto &s : sphereInclusionSpecs ) {
            if ( s.number == couplingInclusionId ) { incl = &s; break; }
        }
        if ( incl == nullptr ) {
            converter::errorf("#@coupling inclusion %d: no matching #@diskinclusion <id> ... itz ...",
                              couplingInclusionId);
        }
        const double effR = incl->radius + 0.5 * incl->itz;
        oofem::IntArray vep, cs;
        oofem::FloatArray dA(3), dB(3);
        for ( int i = 0; i < nVorL; ++i ) {
            this->giveVoronoiLine(i + 1)->giveCrossSectionVertices(cs);
            if ( cs.giveSize() != 2 ) continue;
            this->giveDelaunayVertex(cs.at(1))->giveCoordinates(dA);
            this->giveDelaunayVertex(cs.at(2))->giveCoordinates(dB);
            const double dA2 = ( dA.at(1) - incl->cx ) * ( dA.at(1) - incl->cx ) +
                               ( dA.at(2) - incl->cy ) * ( dA.at(2) - incl->cy );
            const double dB2 = ( dB.at(1) - incl->cx ) * ( dB.at(1) - incl->cx ) +
                               ( dB.at(2) - incl->cy ) * ( dB.at(2) - incl->cy );
            // ITZ radial edge: straddles the inclusion circle (mirrors
            // resolveInclusionMaterial's effR = radius + 0.5*itz interface test).
            const bool straddles = ( dA2 < effR * effR ) != ( dB2 < effR * effR );
            if ( !straddles ) continue;
            auto smIt = smElemForEdge.find( { std::min(cs.at(1), cs.at(2)),
                                              std::max(cs.at(1), cs.at(2)) } );
            if ( smIt == smElemForEdge.end() ) continue;
            const int smElem = smIt->second;
            this->giveVoronoiLine(i + 1)->giveLocalVertices(vep);
            if ( vep.giveSize() != 2 ) continue;
            for ( int k = 1; k <= 2; ++k ) {
                const int vv = vep.at(k);
                if ( vv != 0 && nodeMap[ vv ] != 0 ) {
                    dirichletNodeElems[ nodeMap[ vv ] ].push_back(smElem);
                }
            }
        }
    }

    // #@CTL substitution. Note: for transport, control vertices remain
    // Delaunay vertex ids — they correspond to the original input sites,
    // not Voronoi vertices. Periodic emission would also remap; for now
    // we leave them as raw Delaunay ids since transport BCs typically
    // reference Voronoi nodes (the temperature DOFs live there). Users
    // can keep #@controlvertex referring to a Delaunay site for source/
    // sink boundary conditions if their model needs it; otherwise they
    // can just reference Voronoi node ids directly in the control file.
    std::vector< std::pair< std::string, int > > sortedCtlTokens;
    sortedCtlTokens.reserve(controlNodeIds.size());
    for ( const auto &kv : controlNodeIds ) {
        sortedCtlTokens.emplace_back("#@CTL" + std::to_string(kv.first), kv.second);
    }
    std::sort(sortedCtlTokens.begin(), sortedCtlTokens.end(),
              [](const auto &a, const auto &b) { return a.first.size() > b.first.size(); });

    auto replaceAll = [](std::string &s, const std::string &needle, const std::string &replacement) {
        if ( needle.empty() ) return;
        size_t pos = 0;
        while ( ( pos = s.find(needle, pos) ) != std::string::npos ) {
            s.replace(pos, needle.size(), replacement);
            pos += replacement.size();
        }
    };
    auto substitute = [ & ](std::string &s) {
        for ( const auto &tok : sortedCtlTokens ) {
            replaceAll(s, tok.first, std::to_string(tok.second));
        }
    };

    std::ifstream ctrl(controlFileName);
    std::ofstream out(fileName);
    if ( !ctrl ) {
        converter::error("give2DTMOutput: Cannot open control file");
    }
    if ( !out ) {
        converter::error("give2DTMOutput: Cannot open output file");
    }

    // Bounds for #@nodebc face matching (region 1's bounding box — same
    // box used by #@slaveside).
    oofem::FloatArray nbBounds;
    this->giveRegion(1)->defineBoundaries(nbBounds);
    // Collect bc ids from #@nodebc (axis-aligned bbox face matching).
    auto collectFaceBCs = [ & ](const oofem::FloatArray &c, std::vector< int > &ids) {
        for ( const auto &nb : nodeBCSpecs ) {
            if ( nb.axis < 1 || nb.axis > 2 ) continue;
            const double faceCoord = nb.sideMax ? nbBounds.at(2 * nb.axis)
                                                : nbBounds.at(2 * nb.axis - 1);
            if ( std::abs(c.at(nb.axis) - faceCoord) < tol ) {
                ids.push_back(nb.bcId);
            }
        }
    };
    // Collect bc ids from #@edgebc (nodes on a region's edge, any region type).
    auto collectEdgeBCs = [ & ](const oofem::FloatArray &c, std::vector< int > &ids) {
        for ( const auto &eb : edgeBCSpecs ) {
            Region *r = this->giveRegion(eb.regionId);
            if ( r && r->onBoundary(c.at(1), c.at(2), tol) ) {
                ids.push_back(eb.bcId);
            }
        }
    };
    // Emit a single inline `bc <n> <ids...>` record (one per node, merged).
    auto emitNodeBCs = [ & ](std::ostream &os, const std::vector< int > &ids) {
        if ( ids.empty() ) return;
        os << " bc " << ids.size();
        for ( int id : ids ) os << " " << id;
    };

    std::string line;
    bool injected = false;
    while ( std::getline(ctrl, line) ) {
        std::string t = line;
        size_t pos = t.find_first_not_of(" \t");
        if ( pos != std::string::npos ) {
            t.erase(0, pos);
        } else {
            t.clear();
        }

        if ( !injected && t.rfind("ncrosssect", 0) == 0 ) {
            std::istringstream iss(t);
            std::string token;
            out << "ndofman " << emittedNodes
                << " nelem " << emittedElems << " ";
            const int nCoupling = ( int ) dirichletNodeElems.size();
            while ( iss >> token ) {
                // Dirichlet coupling adds one LatticeDirichletCoupling BC and one
                // single-node Set per midline transport node; bump the template's
                // nbc / nset so the emitted records at #@couplingbc / #@couplingset
                // are counted. Remember the originals so coupling ids start above
                // any BCs / sets the template already declares.
                if ( token == "nbc" && nCoupling > 0 ) {
                    int n = 0; iss >> n;
                    dirichletBcIdBase = n;
                    out << "nbc " << ( n + nCoupling ) << " ";
                    continue;
                }
                if ( token == "nset" && nCoupling > 0 ) {
                    int n = 0; iss >> n;
                    dirichletSetIdBase = n;
                    out << "nset " << ( n + nCoupling ) << " ";
                    continue;
                }
                out << token << " ";
            }
            out << "\n";

            // Interior Voronoi vertices → 2D nodes.
            oofem::FloatArray coords(3);
            for ( int i = 0; i < nVorV; ++i ) {
                if ( nodeMap[ i + 1 ] == 0 ) continue;
                this->giveVoronoiVertex(i + 1)->giveCoordinates(coords);
                out << "node " << nodeMap[ i + 1 ]
                    << " coords 2 " << std::scientific
                    << coords.at(1) << " " << coords.at(2);
                std::vector< int > ids;
                collectFaceBCs(coords, ids);
                collectEdgeBCs(coords, ids);
                emitNodeBCs(out, ids);
                out << "\n";
            }

            // Per-edge boundary nodes (one per crossing Voronoi ray, placed
            // at the midpoint of its dual Delaunay boundary edge). #@nodebc
            // tagging applies the same way as for interior nodes.
            // Allocation order in the pre-pass walked Voronoi lines low → high
            // and assigned strictly increasing ids, so emitting in the same
            // walk order produces an in-order id sequence.
            {
                int allocIdx = 0;
                for ( int i = 0; i < nVorL; ++i ) {
                    if ( boundaryNodeForLine[ i + 1 ] == 0 ) continue;
                    const auto &c = boundaryNodeCoords[ allocIdx++ ];
                    out << "node " << boundaryNodeForLine[ i + 1 ]
                        << " coords 2 " << std::scientific
                        << c.at(1) << " " << c.at(2);
                    std::vector< int > ids;
                    collectFaceBCs(c, ids);
                    collectEdgeBCs(c, ids);
                    // Prescribe the pore pressure on coupled hole-rim transport
                    // nodes via inline bc → the TM template's BoundaryCondition.
                    if ( boundaryNodeIsCoupledRim[ i + 1 ] ) {
                        ids.push_back(couplingTmBc);
                    }
                    emitNodeBCs(out, ids);
                    out << "\n";
                }
            }

            // Voronoi lines → latticemt2D elements. Material is resolved
            // through the same `notch` / `inclusion` pipeline as SM, but
            // applied to the DUAL Delaunay-edge endpoints (so the per-edge
            // override matches the corresponding SM element). Boundary-
            // crossing rays use the per-edge boundary node id allocated in
            // the pre-pass.
            oofem::IntArray endpoints, crossSectionNodes;
            oofem::FloatArray vA(3), vB(3), dA(3), dB(3);
            int elemCounter = 0;
            for ( int i = 0; i < nVorL; ++i ) {
                this->giveVoronoiLine(i + 1)->giveLocalVertices(endpoints);
                if ( endpoints.giveSize() != 2 ) continue;
                const int a = endpoints.at(1), b = endpoints.at(2);
                const bool inA = ( a != 0 && nodeMap[ a ] != 0 );
                const bool inB = ( b != 0 && nodeMap[ b ] != 0 );

                if ( a != 0 && b != 0 &&
                     wasVoronoiOriginallyInsideDeletingNotch(a) &&
                     wasVoronoiOriginallyInsideDeletingNotch(b) ) continue;

                int n1 = 0, n2 = 0;
                if ( inA && inB ) {
                    n1 = nodeMap[ a ];
                    n2 = nodeMap[ b ];
                } else if ( inA != inB ) {
                    const int bnd = boundaryNodeForLine[ i + 1 ];
                    if ( bnd == 0 ) continue;  // crossing ray that didn't qualify
                    n1 = inA ? nodeMap[ a ] : bnd;
                    n2 = inA ? bnd          : nodeMap[ b ];
                } else {
                    continue;
                }

                this->giveVoronoiLine(i + 1)->giveCrossSectionVertices(crossSectionNodes);
                if ( crossSectionNodes.giveSize() != 2 ) continue;

                this->giveDelaunayVertex(crossSectionNodes.at(1))->giveCoordinates(dA);
                this->giveDelaunayVertex(crossSectionNodes.at(2))->giveCoordinates(dB);

                // Endpoint coords for gauss-point centroid: use the actual
                // emitted node positions (boundary node coord for the snapped
                // end), so gpCoords lies on the truncated strut.
                if ( inA ) {
                    this->giveVoronoiVertex(a)->giveCoordinates(vA);
                } else {
                    vA = boundaryNodeCoord(dA, dB);
                }
                if ( inB ) {
                    this->giveVoronoiVertex(b)->giveCoordinates(vB);
                } else {
                    vB = boundaryNodeCoord(dA, dB);
                }

                const double ddx = dA.at(1) - dB.at(1);
                const double ddy = dA.at(2) - dB.at(2);
                const double width = std::sqrt(ddx * ddx + ddy * ddy);
                const double gx = 0.5 * ( vA.at(1) + vB.at(1) );
                const double gy = 0.5 * ( vA.at(2) + vB.at(2) );

                int mat = resolveNotchMaterial(dA, dB, 1);
                mat = resolveInclusionMaterial(dA, dB, mat);

                out << "latticemt2D " << ++elemCounter
                    << " nodes 2 " << n1 << " " << n2
                    << " crossSect " << mat << " mat " << mat << " dim 2"
                    << " thick " << latticeThickness
                    << " width " << width
                    << " gpCoords 2 " << gx << " " << gy;
                if ( emitLumpedCapacity ) {
                    out << " lumpedcapacity 1";
                }
                out << "\n";
                // tmElemForEdge for this element was recorded in the numbering
                // pre-pass above (id == elemCounter here).
            }
            injected = true;
            continue;
        }

        // #@couplingbc — emit one LatticeDirichletCoupling per midline transport
        // node: its pore pressure is driven by the flanking radial ITZ structural
        // elements. dof 11 is the transport pressure (P_f); `values 1 0.` is a
        // placeholder overridden by the BC's give().
        if ( t.rfind("#@couplingbc", 0) == 0 ) {
            int bcId = dirichletBcIdBase;
            int setId = dirichletSetIdBase;
            for ( const auto &kv : dirichletNodeElems ) {
                ++bcId; ++setId;
                out << "LatticeDirichletCoupling " << bcId
                    << " loadTimeFunction " << couplingLtf
                    << " dofs 1 11 values 1 0."
                    << " couplingelements " << kv.second.size();
                for ( int e : kv.second ) out << " " << e;
                out << " set " << setId << "\n";
            }
            continue;
        }
        // #@couplingset — one single-node Set per coupling BC (the midline node).
        if ( t.rfind("#@couplingset", 0) == 0 ) {
            int setId = dirichletSetIdBase;
            for ( const auto &kv : dirichletNodeElems ) {
                ++setId;
                out << "Set " << setId << " nodes 1 " << kv.first << "\n";
            }
            continue;
        }

        if ( !isConverterDirective(t) ) {
            substitute(line);
            out << line << "\n";
        }
    }
}


void Grid::give2DTMOutput(const std::string &fileName)
{
    // Standalone 2D TM writer (#@grid 2dTM): number then emit. The combined
    // 2dSMTM run instead numbers both domains up front (see give2DSMTMOutput).
    TMNumbering2D nb;
    numberTM2D(nb);
    emitTM2D(nb, fileName);
}

//#endif
