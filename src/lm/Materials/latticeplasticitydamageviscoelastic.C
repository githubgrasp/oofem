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

#include "latticeplasticitydamageviscoelastic.h"
#include "gausspoint.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "Elements/latticestructuralelement.h"
#include "datastream.h"
#include "contextioerr.h"
#include "classfactory.h"


namespace oofem {
REGISTER_Material(LatticePlasticityDamageViscoelastic);

LatticePlasticityDamageViscoelastic::LatticePlasticityDamageViscoelastic(int n, Domain *d) : LatticePlasticityDamage(n, d)
{}

void
LatticePlasticityDamageViscoelastic::initializeFrom(const std::shared_ptr<InputRecord> &ir)
{
    LatticePlasticityDamage::initializeFrom(ir);

    IR_GIVE_FIELD(ir, viscoMat, _IFT_LatticePlasticityDamageViscoelastic_viscoMat); // number of slave material

    RheoChainMaterial *rheoMat = this->giveViscoelasticMaterial(this->viscoMat);

    // override elastic modulus by the one given by the compliance function
    timeFactor = 0.;
    IR_GIVE_FIELD(ir, timeFactor, _IFT_LatticePlasticityDamageViscoelastic_timeFactor); // timeConversion equal to 1 day in current time units of the analysis

    double E28 = 1. / rheoMat->computeCreepFunction(timeFactor * 28.01, timeFactor * 28., NULL, NULL); // modulus of elasticity evaluated at 28 days, duration of loading 15 min

    this->eNormalMean = E28; // swap elastic modulus/stiffness

    if ( ir->hasField(_IFT_LatticePlasticityDamageViscoelastic_timedepfracturing) ) {
        this->fib = true;
        IR_GIVE_FIELD(ir, fib_fcm28, _IFT_LatticePlasticityDamageViscoelastic_fcm28);
        IR_GIVE_FIELD(ir, fib_s, _IFT_LatticePlasticityDamageViscoelastic_fib_s);
        IR_GIVE_FIELD(ir, stiffnessFactor, _IFT_LatticePlasticityDamageViscoelastic_stiffnessFactor);
    }
}


std::unique_ptr< MaterialStatus >
LatticePlasticityDamageViscoelastic::CreateStatus(GaussPoint *gp) const
{
    return std::make_unique< LatticePlasticityDamageViscoelasticStatus >(1, LatticePlasticityDamageViscoelastic::domain, gp);
}


void
LatticePlasticityDamageViscoelastic::initSlaveViscoStatus(GaussPoint *gp) const
{
    auto status = static_cast< LatticePlasticityDamageViscoelasticStatus * >( this->giveStatus(gp) );
    RheoChainMaterial *rheoMat = static_cast< RheoChainMaterial * >( domain->giveMaterial(this->viscoMat) );
    rheoMat->giveStatus(status->giveSlaveGaussPointVisco() );
}


void
LatticePlasticityDamageViscoelastic::saveIPContext(DataStream &stream, ContextMode mode, GaussPoint *gp)
{
    this->initSlaveViscoStatus(gp);
    LatticePlasticityDamage::saveIPContext(stream, mode, gp);
}


void
LatticePlasticityDamageViscoelastic::restoreIPContext(DataStream &stream, ContextMode mode, GaussPoint *gp)
{
    // on restart the slave status does not exist yet
    this->initSlaveViscoStatus(gp);
    LatticePlasticityDamage::restoreIPContext(stream, mode, gp);
}


bool
LatticePlasticityDamageViscoelastic::evaluatePlasticityDamage(FloatArrayF< 6 > &stress, FloatArrayF< 6 > &strain, const FloatArrayF< 6 > &creepStress, const FloatArrayF< 6 > &stiffness, double ratio, GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< LatticePlasticityDamageViscoelasticStatus * >( this->giveStatus(gp) );

    stress = this->performPlasticityReturn(gp, strain, tStep);
    if ( status->giveTempDeletionFlag() == 1 || status->giveTempReturnFailedFlag() == 1 ) {
        return false;
    }

    // rotations do not enter the yield and damage functions, so that they follow directly from the damage
    this->performDamageEvaluation(gp, strain, tStep);
    double omega = status->giveTempDamage();
    for ( int i = 4; i <= 6; i++ ) {
        if ( stiffness.at(i) > 0. ) {
            strain.at(i) = creepStress.at(i) / ( stiffness.at(i) * ( ratio + ( 1. - ratio ) * ( 1. - omega ) ) );
        }
        stress.at(i) = stiffness.at(i) * strain.at(i);
    }
    // damage strain and crack width depend on the rotations
    this->performDamageEvaluation(gp, strain, tStep);

    const double normalStress = stress.at(1) - omega * this->computeDamagedPart( stress.at(1) );
    stress *= ( 1. - omega );
    stress.at(1) = normalStress;
    return true;
}


FloatArrayF< 6 >
LatticePlasticityDamageViscoelastic::giveLatticeStress3d(const FloatArrayF< 6 > &totalStrain,
                                                         GaussPoint *gp,
                                                         TimeStep *tStep)
{
    // The stress is the same in the viscoelastic and in the plasticity-damage part:
    //   s = s0 - r * D * ei   and   s = s(e), with ei = e - s / D
    // where s0 is the viscoelastic stress without inelastic strain, r the ratio of the incremental
    // viscoelastic modulus and the elastic modulus, and e the elastic plus inelastic strain.
    // The viscoelastic part is linear within a step, which gives for e
    //   g(e) = ( 1 - r ) * s(e) + r * D * e - s0 = 0
    // solved with Newton's method for the normal and shear components.

    auto status = static_cast< LatticePlasticityDamageViscoelasticStatus * >( this->giveStatus(gp) );
    RheoChainMaterial *rheoMat = static_cast< RheoChainMaterial * >( domain->giveMaterial(this->viscoMat) );
    GaussPoint *rChGP = status->giveSlaveGaussPointVisco();

    // the status of the viscoelastic material has to exist before initTempStatus() is called
    rheoMat->giveStatus(rChGP);
    this->passCoupledHumidity(rheoMat, rChGP, gp);

    status->initTempStatus();

    if ( status->giveTempDeletionFlag() == 1 ) {
        FloatArrayF< 6 >zeroStress;
        status->letTempLatticeStressBe(zeroStress);
        return zeroStress;
    }

    auto viscoStrain = totalStrain;
    FloatArray indepStrain = this->computeStressIndependentStrainVector(gp, tStep, VM_Total);
    if ( indepStrain.giveSize() > 0 ) {
        viscoStrain -= FloatArrayF< 6 >(indepStrain);
    }

    FloatArray help;
    rheoMat->giveRealStressVector(help, rChGP, viscoStrain, tStep);
    const FloatArrayF< 6 >creepStress(help);

    const auto stiffnessMatrix = LatticeLinearElastic::give3dLatticeStiffnessMatrix(ElasticStiffness, gp, tStep);
    const auto stiffness = diag(stiffnessMatrix);
    const double ratio = rheoMat->giveEModulus(rChGP, tStep) / this->eNormalMean;

    const double strength = max( this->giveTensileStrength(gp, tStep), 1.e-3 * this->giveCompressiveStrength(gp, tStep) );
    const double tolerance = 1.e-9 * strength;
    const double perturbation = 1.e-3 * strength / this->eNormalMean;
    const int maxIterations = 50, maxCuts = 12;

    FloatArrayF< 6 >stress;
    bool returnFailed = false;
    auto computeResidual = [ & ](FloatArrayF< 3 > &g, FloatArrayF< 6 > &strain) {
        bool success = this->evaluatePlasticityDamage(stress, strain, creepStress, stiffness, ratio, gp, tStep);
        for ( int i = 1; i <= 3; i++ ) {
            g.at(i) = ( 1. - ratio ) * stress.at(i) + ratio * stiffness.at(i) * strain.at(i) - creepStress.at(i);
        }
        if ( !success ) {
            // a trial strain must not delete the element
            status->setTempDeletionFlag(0);
            status->setTempReturnFailedFlag(0);
            returnFailed = true;
        }
        return success && std::isfinite( norm(g) );
    };

    // elastic solution as starting point
    FloatArrayF< 6 >strain;
    for ( int i = 1; i <= 6; i++ ) {
        strain.at(i) = stiffness.at(i) > 0. ? creepStress.at(i) / stiffness.at(i) : viscoStrain.at(i);
    }

    FloatArrayF< 3 >g;
    bool success = computeResidual(g, strain);
    if ( !success ) {
        // restart from the strain of the last step
        const auto oldStrain = status->giveReducedLatticeStrain();
        for ( int i = 1; i <= 3; i++ ) {
            strain.at(i) = oldStrain.at(i);
        }
        success = computeResidual(g, strain);
    }

    double error = norm(g);
    for ( int nite = 0; success && error > tolerance && nite < maxIterations; nite++ ) {
        FloatMatrixF< 3, 3 >jacobian;
        for ( int j = 1; j <= 3; j++ ) {
            auto pertStrain = strain;
            FloatArrayF< 3 >gPert;
            const double delta = g.at(j) > 0. ? -perturbation : perturbation;
            pertStrain.at(j) += delta;
            const bool valid = computeResidual(gPert, pertStrain);
            for ( int i = 1; i <= 3; i++ ) {
                jacobian.at(i, j) = valid ? ( gPert.at(i) - g.at(i) ) / delta : ( i == j ? stiffness.at(i) : 0. );
            }
        }

        // Newton step, followed by a step with the elastic stiffness if the residual cannot be reduced
        bool improved = false;
        auto newton = solve_check(jacobian, g);
        for ( int attempt = newton.first ? 0 : 1; attempt < 2 && !improved; attempt++ ) {
            auto step = newton.second;
            if ( attempt == 1 ) {
                for ( int i = 1; i <= 3; i++ ) {
                    step.at(i) = g.at(i) / stiffness.at(i);
                }
            }
            for ( int cut = 0; cut < maxCuts && !improved; cut++, step *= 0.5 ) {
                auto newStrain = strain;
                for ( int i = 1; i <= 3; i++ ) {
                    newStrain.at(i) -= step.at(i);
                }
                FloatArrayF< 3 >gNew;
                if ( computeResidual(gNew, newStrain) && norm(gNew) < error ) {
                    strain = newStrain;
                    g = gNew;
                    error = norm(gNew);
                    improved = true;
                }
            }
        }
        if ( !improved ) {
            break;
        }
    }

    // state at the solution
    this->evaluatePlasticityDamage(stress, strain, creepStress, stiffness, ratio, gp, tStep);
    if ( returnFailed && !( error <= 1.e-3 * strength ) ) {
        // no solution because the plasticity return does not converge
        this->processFailedReturn(gp);
    }
    if ( status->giveTempReturnFailedFlag() == 1 ) {
        return status->giveLatticeStress();
    }
    if ( status->giveTempDeletionFlag() == 1 ) {
        FloatArrayF< 6 >zeroStress;
        status->letTempLatticeStressBe(zeroStress);
        return zeroStress;
    }

    if ( !( error <= 1.e-3 * strength ) ) {
        OOFEM_WARNING("Stress error %e between viscoelastic and plasticity-damage part in element %d", error, gp->giveElement()->giveNumber() );
    }

    viscoStrain -= status->giveTempPlasticLatticeStrain() + FloatArrayF< 6 >( status->giveTempDamageLatticeStrain() );
    rheoMat->giveRealStressVector(help, rChGP, viscoStrain, tStep);
    FloatArrayF< 6 >viscoStress(help);

    // fluid pressure acts on the solid only if the material is saturated
    viscoStress.at(1) += this->biotCoefficient * this->giveSaturatedCouplingPressure(gp);

    status->letTempLatticeStrainBe(totalStrain);
    status->letTempLatticeStressBe(viscoStress);
    status->letTempReducedLatticeStrainBe(strain);

    return viscoStress;
}

double
LatticePlasticityDamageViscoelastic::giveCompressiveStrength(GaussPoint *gp, TimeStep *tStep) const
{
    if ( fib ) {
        double equivalentTime = this->giveEquivalentTime(gp, tStep);
        double fcm = exp(this->fib_s * ( 1. - sqrt(28. * this->timeFactor / equivalentTime) ) ) * this->fib_fcm28;
        return fcm / this->fib_fcm28 * LatticePlasticityDamage::giveCompressiveStrength(gp, tStep);
    } else {
        return LatticePlasticityDamage::giveCompressiveStrength(gp, tStep);
    }
}


double
LatticePlasticityDamageViscoelastic::giveTensileStrength(GaussPoint *gp, TimeStep *tStep) const
{
    // check if the fracture properties are constant or time-dependent
    double ftm = 1.;
    double ftm28 = 1.;

    if ( fib ) {
        double equivalentTime = this->giveEquivalentTime(gp, tStep);
        double fcm = exp(this->fib_s * ( 1. - sqrt(28. * this->timeFactor / equivalentTime) ) ) * this->fib_fcm28;

        //Calculate the aged tensile strength
        if ( fcm >= 58. ) {
            ftm = 2.12 * log(1. + 0.1 * fcm) * 1.e6 / this->stiffnessFactor;
        } else if ( fcm <= 20. ) {
            ftm = 0.07862 * fcm * 1.e6 / this->stiffnessFactor; // 12^(2/3) * 0.3 / 20 = 0.07862
        } else {
            ftm = 0.3 * pow(fcm - 8., 2. / 3.) * 1.e6 / this->stiffnessFactor; //5.1-3a
        }

        //Do the same for the 28 day compressive strength
        if ( this->fib_fcm28 >= 58. ) {
            ftm28 = 2.12 * log(1. + 0.1 * this->fib_fcm28) * 1.e6 / this->stiffnessFactor;
        } else if ( this->fib_fcm28 <= 20. ) {
            ftm28 = 0.07862 * this->fib_fcm28 * 1.e6 / this->stiffnessFactor; // 12^(2/3) * 0.3 / 20 = 0.07862
        } else {
            ftm28 = 0.3 * pow(this->fib_fcm28 - 8., 2. / 3.) * 1.e6 / this->stiffnessFactor; //5.1-3a
        }
        return ftm / ftm28 * LatticePlasticityDamage::giveTensileStrength(gp, tStep);
    } else {
        return LatticePlasticityDamage::giveTensileStrength(gp, tStep);
    }
}


FloatMatrixF< 6, 6 >
LatticePlasticityDamageViscoelastic::give3dLatticeStiffnessMatrix(MatResponseMode rmode, GaussPoint *gp, TimeStep *tStep) const
{
    LatticePlasticityDamageViscoelasticStatus *status = static_cast< LatticePlasticityDamageViscoelasticStatus * >( this->giveStatus(gp) );
    GaussPoint *slaveGp;

    // get status of the slave viscoelastic material
    slaveGp = status->giveSlaveGaussPointVisco();

    // get viscoelastic material
    RheoChainMaterial *rheoMat = static_cast< RheoChainMaterial * >( domain->giveMaterial(this->viscoMat) );

    this->passCoupledHumidity(rheoMat, slaveGp, gp);
    double Eincr = rheoMat->giveEModulus(slaveGp, tStep);

    auto answer = LatticeLinearElastic::give3dLatticeStiffnessMatrix(ElasticStiffness, gp, tStep);

    answer *= ( Eincr / this->eNormalMean );

    if ( rmode == ElasticStiffness ) {
        return answer;
    } else if ( ( rmode == SecantStiffness ) || ( rmode == TangentStiffness ) ) {
        const bool deleted = status->giveTempDeletionFlag() == 1;
        double omega = deleted ? 0.99999 : min(status->giveTempDamage(), 0.99999);
        const double elasticNormal = answer.at(1, 1);
        answer *= ( 1. - omega );
        if ( this->closureStress > 0. && !deleted ) {
            // tangent of the closure law in series with the creep strain, for constant damage and plastic strain
            const double effectiveStress = this->eNormalMean * ( status->giveTempReducedLatticeStrain().at(1) - status->giveTempPlasticLatticeStrain().at(1) );
            const double reduction = 1. - omega * this->computeDDamagedPart(effectiveStress);
            const double ratio = Eincr / this->eNormalMean;
            answer.at(1, 1) = elasticNormal * reduction / ( ratio + ( 1. - ratio ) * reduction );
        }
        return answer;
    } else {
        OOFEM_ERROR("Unsupported stiffness mode\n");
        return answer;
    }
}

int
LatticePlasticityDamageViscoelastic::giveIPValue(FloatArray &answer,
                                                 GaussPoint *gp,
                                                 InternalStateType type,
                                                 TimeStep *tStep)
{
    if ( ( type == IST_DryingShrinkageTensor ) ||
         ( type == IST_AutogenousShrinkageTensor ) ||
         ( type == IST_TotalShrinkageTensor ) ||
         ( type == IST_CreepStrainTensor ) ||
         ( type == IST_DryingShrinkageTensor ) ||
         ( type == IST_ThermalStrainTensor ) ) {
        LatticePlasticityDamageViscoelasticStatus *status = static_cast< LatticePlasticityDamageViscoelasticStatus * >( this->giveStatus(gp) );

        RheoChainMaterial *rheoMat = static_cast< RheoChainMaterial * >( domain->giveMaterial(this->viscoMat) );
        return rheoMat->giveIPValue(answer, status->giveSlaveGaussPointVisco(), type, tStep);
    }

    return LatticePlasticityDamage::giveIPValue(answer, gp, type, tStep);
}


int LatticePlasticityDamageViscoelastic::checkConsistency()
{
    RheoChainMaterial *rheoMat = static_cast< RheoChainMaterial * >( domain->giveMaterial(this->viscoMat) );

    if ( rheoMat->giveAlphaOne() != this->alphaOne ) {
        OOFEM_ERROR("a1 must be set to the same value in both master and viscoelastic slave materials");
    }

    if ( rheoMat->giveAlphaTwo() != this->alphaTwo ) {
        OOFEM_ERROR("a2 must be set to the same value in both master and viscoelastic slave materials");
    }

    if ( rheoMat->giveAlphaThree() != this->alphaThree ) {
      OOFEM_ERROR("a3 must be set to the same value in both master and viscoelastic slave materials");
    }

    GaussPoint *noGP = NULL;
    if ( rheoMat->give(tAlpha, noGP) != 0. ) {
        OOFEM_ERROR("tAlpha must be set to 0. in slave viscoelastic material");
    }


    return FEMComponent::checkConsistency();
}

double
LatticePlasticityDamageViscoelastic::giveEquivalentTime(GaussPoint *gp, TimeStep *tStep) const
{
    RheoChainMaterial *rheoMat = static_cast< RheoChainMaterial * >( domain->giveMaterial(this->viscoMat) );

    LatticePlasticityDamageViscoelasticStatus *status = static_cast< LatticePlasticityDamageViscoelasticStatus * >( this->giveStatus(gp) );

    return rheoMat->giveEquivalentTime(status->giveSlaveGaussPointVisco(), tStep);
}


LatticePlasticityDamageViscoelasticStatus::LatticePlasticityDamageViscoelasticStatus(int n, Domain *d, GaussPoint *gp) :
    LatticePlasticityDamageStatus(n, d, gp), slaveGpVisco(std::make_unique< GaussPoint >(gp->giveIntegrationRule(), 0, gp->giveNaturalCoordinates(), 0., gp->giveMaterialMode() ) )
{}

void
LatticePlasticityDamageViscoelasticStatus::initTempStatus()
//
// initializes temp variables according to variables form previous equlibrium state.
{
    LatticePlasticityDamageStatus::initTempStatus();

    // at this point rheomat :: giveStatus (viscoGP) has to be called first
    RheoChainMaterialStatus *rheoStatus = static_cast< RheoChainMaterialStatus * >( this->giveSlaveGaussPointVisco()->giveMaterialStatus() );

    rheoStatus->initTempStatus();
}

void
LatticePlasticityDamageViscoelasticStatus::printOutputAt(FILE *file, TimeStep *tStep) const
{
    LatticePlasticityDamageStatus::printOutputAt(file, tStep);
    fprintf(file, "\nViscoelastic material:");

    this->giveSlaveGaussPointVisco()->giveMaterialStatus()->printOutputAt(file, tStep);

    fprintf(file, "\n");
}


void
LatticePlasticityDamageViscoelasticStatus::updateYourself(TimeStep *tStep)
//
// updates variables (nonTemp variables describing situation at previous equilibrium state)
// after a new equilibrium state has been reached
// temporary variables are having values corresponding to newly reached equilibrium.
//
{
    this->giveSlaveGaussPointVisco()->giveMaterialStatus()->updateYourself(tStep);

    LatticePlasticityDamageStatus::updateYourself(tStep);
}

void
LatticePlasticityDamageViscoelasticStatus::saveContext(DataStream &stream, ContextMode mode)
//
// saves full information stored in this Status
// no temp variables stored
//
{
    LatticePlasticityDamageStatus::saveContext(stream, mode);

    this->giveSlaveGaussPointVisco()->giveMaterialStatus()->saveContext(stream, mode);
}

void
LatticePlasticityDamageViscoelasticStatus::restoreContext(DataStream &stream, ContextMode mode)
//
// restores full information stored in stream to this Status
//
{
    LatticePlasticityDamageStatus::restoreContext(stream, mode);

    this->giveSlaveGaussPointVisco()->giveMaterialStatus()->restoreContext(stream, mode);
}
}     // end namespace oofem
