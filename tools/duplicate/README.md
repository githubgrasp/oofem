# duplicate: bond links between bars and continuum

Post-processes an OOFEM input file in which reinforcement bars (truss or frame
elements) share the domain with a continuum mesh, but not its nodes. Each bar
node is duplicated. The duplicate becomes a hanging node constrained to the
continuum element it lies in, and the bar node and its duplicate are joined by
a bond link element. The bond-slip law is then set by the link's material.

Typical pipeline:

    t3d -i mesh.in -o mesh.out
    t3d2oofem oofem.t3d.ctrl mesh.out oofemTemp.in
    duplicate oofemTemp.in oofem.in [options]

## Usage

    duplicate inputfile outputfile [--2d | --3d] [--diameter <d>] [--bond <cs> <mat>]
              [--link latticelink3d|intelpoint|latticespoke3d] [--spokes <n>] [--spoke-nu <nu>]
              [--spoke-phase fixed <deg> | random <seed> | golden <deg>]
              [--zone-mat <axis> <lo> <hi> <cs> <mat>]...

| option | meaning | default |
|---|---|---|
| `--2d`, `--3d` | force the mode | from the `domain` record: `2d...` or `planestrain` gives 2D, anything else 3D |
| `--diameter <d>` | bond diameter written to every link (bond area = pi d length). For n bars lumped into one truss, use n times the bar diameter. | 0.016 |
| `--bond <cs> <mat>` | cross section and material of the links | 4 4 |
| `--link <type>` | 3D link element: `latticelink3d` (six DOFs per node, e.g. `latticecs` + `latticeslip`) or `intelpoint` (translations only, `interfacecs` + `linkslip`). `bondlink3dtruss`, removed from OOFEM, is accepted as an alias for `intelpoint` with a warning. Ignored in 2D (always `intelpoint`). | latticelink3d |
| `--spokes <n>` | `latticespoke3d` only: links per bar node (at least 3) | 4 |
| `--spoke-nu <nu>` | `latticespoke3d` only: Poisson ratio of the bar. Adds the neighbouring bar nodes to each link, so that the bar contracts with its axial strain. | 0 (off, two-node links) |
| `--spoke-phase <mode> <v>` | `latticespoke3d` only: angle of the first link at each bar node. `fixed <deg>`: same angle everywhere; `random <seed>`: uniform in [0, 360/n) deg per bar node; `golden <deg>`: start angle advanced by the golden angle (137.5 deg) from bar node to bar node (ascending node id). 0 deg is the projection of global x on the cross-section plane (global y for bars nearly parallel to x). | `fixed 0` |
| `--bar-cs <cs>` | repeatable, 3D: only `truss3d`/`lattice3d` elements with these cross sections are bars; the other ones (e.g. truss hoops of a confining tube) are copied unchanged and get no links | all are bars |
| `--zone-mat <axis> <lo> <hi> <cs> <mat>` | repeatable: bond length in the band `[lo,hi]` of the `<axis>` (x/y/z) coordinate gets `<cs> <mat>` instead; first match wins. The tributary length of a bar node (one half of each adjacent bar element) is assigned half by half, by the midpoint of each half, so a band edge at a bar node is placed exactly there: that node gets one link per material (same duplicate), each with its part of the length. Use it for a debonded portion (e.g. the loaded-end sleeve of a lap splice): the link stays, so the bar remains laterally constrained, but it points at a zero-bond material. | none |


Without the new options (`--2d`, `--diameter`, `--bond`) a 3D input gives the
same output as before.

Each link gets a tributary bond length: the mean length of the adjacent bar
elements, halved at a bar end. Its direction vector is the mean direction of
the adjacent bar elements. `intelpoint` links take `area` = pi d length (bond
surface) and `normal` = that direction vector; `latticelink3d` links take
`length`, `diameter` and `dirvector`.

## 3D mode

- Bar elements: `truss3d`, `lattice3d` (frame; replaces the obsolete
  `latticeframe3d`). Continuum: `ltrspace`. `latticecontact3d` records (e.g. a
  support plate made by `interface --free` before `duplicate`) are kept as they are. All `lattice3d` records are
  treated as bars, so this mode is not meant for lattice models of the
  concrete itself.
- With `--link intelpoint` the duplicate of every bar node is
  `hangingnode ... dofType 3 2 2 2` (translations only) and the links are
  `intelpoint`. No rotational DOFs are involved, so nothing has to be
  fixed for truss bars. With `lattice3d` bars the bar rotations are then not
  tied to the concrete (as in 2D). The items below are for the default
  `--link latticelink3d`.
- Duplicate of a `lattice3d` node: `continuumframenode ... dofType 6 2 2 2 2 2 2
  dofidmask 6 1 2 3 4 5 6`. Translations and rotations follow the host
  tetrahedron (rotation = 1/2 curl u).
- Duplicate of a `truss3d` node: `hangingnode ... dofType 6 2 2 2 0 0 0
  dofidmask 6 1 2 3 4 5 6`. Only the translations are embedded. The link needs
  six DOFs per node, but a truss node has no rotational stiffness, so the
  rotations of the bar nodes and their duplicates have to be fixed in the
  input (e.g. `bc 6 0 0 0 1 1 1` with a zero boundary condition 1).
- Link: `latticelink3d` (material e.g. `latticeslip`), or `intelpoint`
  with `--link intelpoint` (material e.g. `linkslip`, cross section
  `interfacecs`).
- Writes `Set 1` (bars), `Set 2` (links), `Set 3` (other elements) and the
  fixed sets `Set 4 nodes 1 9`, `Set 5 nodes 1 12`.

## Spoke links (`--link latticespoke3d`)

For frame (`lattice3d`) bars only. Instead of one duplicate per bar node, each
bar node gets `n` hanging nodes (`dofType 3 2 2 2`) on the bar surface, at
radius d/2 and angles phase + 360 k/n deg about the bar axis. Each is joined to
the bar node by a `latticespoke3d` (rigid arm from the bar node, normal =
radial), with `area` = pi d L / n, L being the tributary length, and `axis` =
bar direction, so that jump/traction component 1 is radial, 2 axial and 3
circumferential. The material is
a lattice material with the three-component contact path, e.g.
`latticebondplast` (normal = radial opening/closing, shears = axial and
circumferential slip), on a `latticecs`. Dilatancy of the bond law then loads
the concrete radially. Bar nodes split by `--zone-mat` get one set of links per
material, sharing the same surface nodes. The chosen n and phase are printed to
stderr. With `--spoke-nu` the links get one (bar end) or two additional bar nodes
and `nu`: the radius shrinks by nu times the axial strain between these nodes.
This is valid for elastic bars only: the strain is the total one, so thermal,
plastic and creep strains of the bar are not treated correctly.

## 2D mode

For plane stress / plane strain inputs as written by `t3d2oofem`: header
record with `ndofman`/`nelem`, then the node records, then the element
records, then everything else. That order is kept; no sets are written.

- Bar elements: `truss2d`, or `lattice2d` used as a frame (beam) element.
  Every other record is copied unchanged and in place; the bar nodes stay
  ordinary nodes. All `lattice2d` records are treated as bars, so this mode
  is not meant for lattice models of the concrete itself. `lattice2d`
  without `gpCoords` takes the element midpoint as integration point (zero
  eccentricity), so `t3d2oofem` can write it directly with
  `edgetype lattice2d`.
- Duplicate (`truss2d` bars): `hangingnode ... doftype 2 2 2` with the bar
  node's coordinates, inserted after the last node record.
- Link (`truss2d` bars): `intelpoint` between duplicate (first) and bar
  node (second), inserted after the last element record. The link
  resolves the relative displacement into slip along the bar and a lateral
  component, so bars may have any direction in the x-y plane. Use it with
  e.g. `linkslip` (bond-slip law for the slip, `kl` for the lateral
  stiffness) and an `interfacecs` cross section. `ndofman` and `nelem` are
  updated.

Example (oofem-examples, `cdpm2-bondslip-2d`):

    duplicate oofemTemp.in oofem.in --diameter 0.052 --bond 3 4

The same call is used with `lattice2d` bars (`cdpm2-reinforced-beam-2d`).

### 2D mode with `lattice2d` bars

`lattice2d` bars (frame elements: u, v and rotation per node) get the same
`hangingnode` and `intelpoint` as `truss2d` bars. The link uses only the
translations of both nodes, so the rotation of the bar node is not tied to
the concrete; it is carried by the frame elements.

## Compile

    g++ -std=c++17 -O2 -o duplicate duplicate.C
    # plain g++ may be missing on macOS; clang++ works:
    /usr/bin/clang++ -std=c++17 -O2 -o duplicate duplicate.C
