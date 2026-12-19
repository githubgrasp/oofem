/*
 *
 *                 #####    #####   ######  ######  ###   ###
 *               ##   ##  ##   ##  ##      ##      ## ### ##
 *              ##   ##  ##   ##  ####    ####    ##  #  ##
 *             ##   ##  ##   ##  ##      ##      ##     ##
 *            ##   ##  ##   ##  ##      ##      ##     ##
 *            #####    #####   ##      ######  ##     ##
 *
 *
 *             OOFEM : Object Oriented Finite Element Code
 *
 *               Copyright (C) 1993 - 2026   Borek Patzak
 *
 *
 *
 *       Czech Technical University, Faculty of Civil Engineering,
 *   Department of Structural Mechanics, 166 29 Prague, Czech Republic
 *
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, write to the Free Software
 *  Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
 */

#ifndef latticespoke3d_h
#define latticespoke3d_h

#include "latticecontact3d.h"

///@name Input fields for LatticeSpoke3d
//@{
#define _IFT_LatticeSpoke3d_Name "latticespoke3d"
#define _IFT_LatticeSpoke3d_axis "axis"
#define _IFT_LatticeSpoke3d_nu "nu"
//@}

namespace oofem {
/**
 * Bond link between a frame (bar) node and a continuum node on the bar surface.
 *
 * Node 1 is the bar node with six DOFs, node 2 is a three-DOF continuum (usually
 * hanging) node at the bar surface. A rigid arm a = x2 - x1 carries the bar
 * motion to node 2, so the displacement jump is
 *
 *     [[u]] = u2 - ( u1 + theta1 x a ),
 *
 * expressed in a local frame whose first axis is the normal (by default the arm
 * direction, i.e. radial). Several links arranged radially around the bar
 * ("spokes") give a bond model with radial (normal) and tangential slip, so
 * dilatancy of the bond law produces radial pressure on the concrete.
 *
 * Input, material and output are as for latticecontact3d: `area` is the bond
 * area represented by the link (e.g. pi*d*L/N for N spokes at a bar node with
 * tributary length L), `normal` optionally overrides the arm direction. The
 * material receives the three translational jump components.
 *
 * With `axis` (the bar direction) the local frame is fixed as n = radial,
 * s = bar axis (made orthogonal to n), t = n x s, so jump component 2 is the
 * axial slip and component 3 the circumferential slip. Without it, s and t are
 * arbitrary in the plane normal to n; the response does not depend on this
 * when the material is isotropic in shear (e.g. latticebondplast).
 *
 * Poisson contraction of the bar (optional): with `nu` and one or two additional
 * bar nodes the arm a shortens with the axial strain eps of the bar,
 *
 *     [[u]] = u2 - ( u1 + theta1 x a - nu eps a ),
 *     eps = ( uB - uA ) . ( xB - xA ) / |xB - xA|^2,
 *
 * where a is taken without its part along the bar. `nodes 4 bar surface A B`
 * uses the two neighbours of the bar node, `nodes 3 bar surface B` is for the end
 * of a bar (A = bar node). The term is linear in the displacements, so the radial
 * traction also acts on the bar nodes A and B (virtual work). Only the three
 * translations of the additional nodes are used.
 *
 * The contraction is valid for elastic bars only: eps is the total axial strain,
 * so thermal, plastic and creep strains of the bar are also multiplied by `nu`
 * (for free thermal expansion the radial displacement has the wrong sign).
 */
class LatticeSpoke3d : public LatticeContact3d
{
protected:
    /// Rigid arm from node 1 to node 2 in local coordinates.
    FloatArray rigid;
    /// Optional bar direction; sets local axis 2 (axial slip).
    FloatArray axisVector;
    /// Poisson ratio of the bar (contraction of the arm, needs three or four nodes).
    double nu = 0.;

public:
    LatticeSpoke3d(int n, Domain *);

    int computeNumberOfDofs() override { return 9 + 3 * ( this->giveNumberOfDofManagers() - 2 ); }

    void giveDofManDofIDMask(int inode, IntArray &) const override;

    void initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority) override;

    void postInitialize() override;

    static ParamKey IPK_LatticeSpoke3d_axis;
    static ParamKey IPK_LatticeSpoke3d_nu;

    void computeGeometryProperties() override;
    void computeLumpedMassMatrix(FloatMatrix &answer, TimeStep *tStep) override;

    const char *giveInputRecordName() const override { return _IFT_LatticeSpoke3d_Name; }
    const char *giveClassName() const override { return "LatticeSpoke3d"; }

protected:
    void computeBmatrixAt(GaussPoint *, FloatMatrix &, int = 1, int = ALL_STRAINS) override;
    bool computeGtoLRotationMatrix(FloatMatrix &) override;
    void computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep) override;
};
} // end namespace oofem
#endif
