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

#include "domain.h"
#include "Elements/latticespoke3d.h"
#include "node.h"
#include "gausspoint.h"
#include "floatmatrix.h"
#include "intarray.h"
#include "floatarray.h"
#include "classfactory.h"
#include "parametermanager.h"
#include "paramkey.h"
#include "lm/CrossSections/latticecrosssection.h"

namespace oofem {
REGISTER_Element(LatticeSpoke3d);

ParamKey LatticeSpoke3d::IPK_LatticeSpoke3d_axis("axis");
ParamKey LatticeSpoke3d::IPK_LatticeSpoke3d_nu("nu");

LatticeSpoke3d :: LatticeSpoke3d(int n, Domain *aDomain) : LatticeContact3d(n, aDomain)
{}


void
LatticeSpoke3d :: initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority)
{
    LatticeContact3d :: initializeFrom(ir, priority);
    ParameterManager &ppm = this->giveDomain()->elementPPM;
    PM_UPDATE_PARAMETER(axisVector, ppm, ir, this->number, IPK_LatticeSpoke3d_axis, priority);
    PM_UPDATE_PARAMETER(nu, ppm, ir, this->number, IPK_LatticeSpoke3d_nu, priority);
    // Two nodes, or three/four with the additional bar nodes for the axial strain.
    if ( this->dofManArray.giveSize() > 2 ) {
        this->numberOfDofMans = this->dofManArray.giveSize();
    }
}


void
LatticeSpoke3d :: postInitialize()
{
    LatticeContact3d :: postInitialize();
    const int nn = this->dofManArray.giveSize();
    if ( nn < 2 || nn > 4 ) {
        OOFEM_ERROR("LatticeSpoke3d %d: needs two, three or four nodes.", this->number);
    }
    if ( this->nu != 0. && nn == 2 ) {
        OOFEM_ERROR("LatticeSpoke3d %d: nu needs one or two additional bar nodes.", this->number);
    }
}


void
LatticeSpoke3d :: giveDofManDofIDMask(int inode, IntArray &answer) const
{
    if ( inode == 1 ) {
        answer = { D_u, D_v, D_w, R_u, R_v, R_w };
    } else {
        answer = { D_u, D_v, D_w };
    }
}


void
LatticeSpoke3d :: computeGeometryProperties()
{
    // Normal (default: node1 -> node2, i.e. along the arm) and local frame as for the contact element.
    LatticeContact3d :: computeGeometryProperties();

    if ( this->axisVector.giveSize() == 3 ) {
        // s = bar axis without its normal part, t = n x s
        FloatArray n(3), s(3), t(3);
        for ( int i = 1; i <= 3; i++ ) {
            n.at(i) = this->localCoordinateSystem.at(1, i);
        }
        s = this->axisVector;
        s.add(-s.dotProduct(n), n);
        if ( s.computeNorm() <= 1.e-8 * this->axisVector.computeNorm() ) {
            OOFEM_ERROR("LatticeSpoke3d %d: axis is zero or parallel to the normal.", this->number);
        }
        s.normalize();
        t.beVectorProductOf(n, s);
        for ( int i = 1; i <= 3; i++ ) {
            this->localCoordinateSystem.at(2, i) = s.at(i);
            this->localCoordinateSystem.at(3, i) = t.at(i);
        }
    }

    FloatArray coordsA(3), coordsB(3), rigidGlobal(3);
    for ( int i = 1; i <= 3; i++ ) {
        coordsA.at(i) = this->giveNode(1)->giveCoordinate(i);
        coordsB.at(i) = this->giveNode(2)->giveCoordinate(i);
    }
    rigidGlobal.beDifferenceOf(coordsB, coordsA);
    this->rigid.beProductOf(this->localCoordinateSystem, rigidGlobal);

    // The constitutive point is at the bar surface (node 2).
    this->globalCentroid = coordsB;
}


void
LatticeSpoke3d :: computeBmatrixAt(GaussPoint *aGaussPoint, FloatMatrix &answer, int li, int ui)
// Jump u2 - (u1 + theta1 x a) in local coordinates; DOF order u1 (1-3), theta1 (4-6), u2 (7-9).
{
    if ( geometryFlag == 0 ) {
        computeGeometryProperties();
    }

    const double a1 = this->rigid.at(1), a2 = this->rigid.at(2), a3 = this->rigid.at(3);

    const int ndofs = this->computeNumberOfDofs();
    answer.resize(3, ndofs);
    answer.zero();

    // -(theta x a) = a x theta
    answer.at(1, 1) = -1.;
    answer.at(1, 5) = -a3;
    answer.at(1, 6) =  a2;
    answer.at(1, 7) =  1.;

    answer.at(2, 2) = -1.;
    answer.at(2, 4) =  a3;
    answer.at(2, 6) = -a1;
    answer.at(2, 8) =  1.;

    answer.at(3, 3) = -1.;
    answer.at(3, 4) = -a2;
    answer.at(3, 5) =  a1;
    answer.at(3, 9) =  1.;

    if ( this->nu != 0. ) {
        // Contraction of the bar: jump += nu eps a, eps = ( uB - uA ) . d / |d|^2, d = xB - xA.
        const bool end = ( this->giveNumberOfDofManagers() == 3 );
        FloatArray dGlobal(3), d;
        for ( int i = 1; i <= 3; i++ ) {
            dGlobal.at(i) = this->giveNode(end ? 3 : 4)->giveCoordinate(i) - this->giveNode(end ? 1 : 3)->giveCoordinate(i);
        }
        const double l2 = dGlobal.dotProduct(dGlobal);
        if ( l2 < 1.e-24 ) {
            OOFEM_ERROR("LatticeSpoke3d %d: the bar nodes for the axial strain coincide.", this->number);
        }
        d.beProductOf(this->localCoordinateSystem, dGlobal);
        FloatArray arm = this->rigid; // without its part along the bar
        arm.add(-arm.dotProduct(d) / l2, d);

        const int colA = end ? 0 : 9, colB = end ? 9 : 12;
        for ( int i = 1; i <= 3; i++ ) {
            for ( int j = 1; j <= 3; j++ ) {
                const double c = this->nu * arm.at(i) * d.at(j) / l2;
                answer.at(i, colA + j) -= c;
                answer.at(i, colB + j) += c;
            }
        }
    }
}


bool
LatticeSpoke3d :: computeGtoLRotationMatrix(FloatMatrix &answer)
{
    FloatMatrix lcs;
    this->giveLocalCoordinateSystem(lcs);

    const int ndofs = this->computeNumberOfDofs();
    answer.resize(ndofs, ndofs);
    answer.zero();
    for ( int k = 0; k < ndofs; k += 3 ) {
        for ( int i = 1; i <= 3; i++ ) {
            for ( int j = 1; j <= 3; j++ ) {
                answer.at(k + i, k + j) = lcs.at(i, j);
            }
        }
    }

    return true;
}


void
LatticeSpoke3d :: computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep)
{
    FloatMatrix d, b, db;

    if ( !this->isActivated(tStep) ) {
        answer.resize(this->computeNumberOfDofs(), this->computeNumberOfDofs());
        answer.zero();
        return;
    }

    GaussPoint *gp = this->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0);
    this->computeBmatrixAt(gp, b);
    this->computeConstitutiveMatrixAt(d, rMode, gp, tStep);

    db.beProductOf(d, b);
    answer.beTProductOf(b, db);
    answer.times(this->area);
}


void
LatticeSpoke3d :: computeLumpedMassMatrix(FloatMatrix &answer, TimeStep *tStep)
{
    // Translational mass only; the bar node's rotational inertia comes from the frame element.
    GaussPoint *gp = integrationRulesArray [ 0 ]->getIntegrationPoint(0);
    double density = static_cast< LatticeCrossSection * >( this->giveCrossSection() )->give('d', gp);
    double halfMass = density * computeVolumeAround(gp) / 2.;
    answer.resize(this->computeNumberOfDofs(), this->computeNumberOfDofs());
    answer.zero();
    for ( int i : { 1, 2, 3, 7, 8, 9 } ) {
        answer.at(i, i) = halfMass;
    }
}
} // end namespace oofem
