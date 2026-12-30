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

#include "latticedamageviscoelastic.h"
#include "gausspoint.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "Elements/latticestructuralelement.h"
#include "datastream.h"
#include "contextioerr.h"
#include "classfactory.h"
#include "math.h"


namespace oofem {
REGISTER_Material(LatticeDamageViscoelastic);

LatticeDamageViscoelastic :: LatticeDamageViscoelastic(int n, Domain *d) : LatticeDamage(n, d)
{}

void
LatticeDamageViscoelastic :: initializeFrom(const std::shared_ptr<InputRecord> &ir)
{
    LatticeDamage :: initializeFrom(ir);

    if ( this->tCrit != 0. ) {
        OOFEM_ERROR("tcrit is not supported, because the viscoelastic material does not depend on tcrit");
    }
    if ( this->calDissFlag != 0 ) {
        OOFEM_ERROR("caldiss is not supported, because the dissipation due to creep is not computed");
    }

    IR_GIVE_FIELD(ir, viscoMat, _IFT_LatticeDamageViscoelastic_viscoMat); // number of slave material

    RheoChainMaterial *rheoMat = this->giveViscoelasticMaterial(this->viscoMat);

    // override elastic modulus by the one given by the compliance function
    double timeFactor = 0.;
    IR_GIVE_FIELD(ir, timeFactor, _IFT_LatticeDamageViscoelastic_timeFactor); // timeConversion equal to 1 day in current time units of the analysis

    double E28 = 1. / rheoMat->computeCreepFunction(timeFactor * 28.01, timeFactor * 28., NULL, NULL); // modulus of elasticity evaluated at 28 days, duration of loading 15 min
    this->e0Mean *= ( this->eNormalMean / E28 ); // transform strain at peak stress accordingly
    this->eNormalMean = E28; // swap elastic modulus/stiffness
}


std::unique_ptr< MaterialStatus >
LatticeDamageViscoelastic :: CreateStatus(GaussPoint *gp) const
{
    return std::make_unique< LatticeDamageViscoelasticStatus >(gp);
}


void
LatticeDamageViscoelastic::initSlaveViscoStatus(GaussPoint *gp) const
{
    auto status = static_cast< LatticeDamageViscoelasticStatus * >( this->giveStatus(gp) );
    RheoChainMaterial *rheoMat = static_cast< RheoChainMaterial * >( domain->giveMaterial(this->viscoMat) );
    rheoMat->giveStatus(status->giveSlaveGaussPointVisco() );
}


void
LatticeDamageViscoelastic::saveIPContext(DataStream &stream, ContextMode mode, GaussPoint *gp)
{
    this->initSlaveViscoStatus(gp);
    LatticeDamage::saveIPContext(stream, mode, gp);
}


void
LatticeDamageViscoelastic::restoreIPContext(DataStream &stream, ContextMode mode, GaussPoint *gp)
{
    // on restart the slave status does not exist yet
    this->initSlaveViscoStatus(gp);
    LatticeDamage::restoreIPContext(stream, mode, gp);
}


FloatArrayF< 6 >
LatticeDamageViscoelastic :: giveLatticeStress3d(const FloatArrayF< 6 > &totalStrain,
                                                 GaussPoint *gp,
                                                 TimeStep *tStep)
{
    auto *status = static_cast< LatticeDamageViscoelasticStatus * >( this->giveStatus(gp) );

    RheoChainMaterial *rheoMat = static_cast< RheoChainMaterial * >( domain->giveMaterial(this->viscoMat) );

    GaussPoint *rChGP = status->giveSlaveGaussPointVisco();
    // just a dummy yet essential call to create a status of viscomaterial. Otherwise initTempStatus() would fail.
    rheoMat->giveStatus(rChGP);
    this->passCoupledHumidity(rheoMat, rChGP, gp);

    // the value from the status seems to be unused except for printout
    status->setE0(this->give(e0_ID, gp) * this->e0Mean);
    status->initTempStatus();

    // strain without the parts which do not depend on the stress
    auto reducedStrain = totalStrain;
    FloatArray indepStrain = this->computeStressIndependentStrainVector(gp, tStep, VM_Total);
    if ( indepStrain.giveSize() > 0 ) {
        reducedStrain -= FloatArrayF< 6 >(indepStrain);
    }

    const auto stiffness = diag( LatticeLinearElastic :: give3dLatticeStiffnessMatrix(ElasticStiffness, gp, tStep) );

    auto computeCreepStress = [ & ](const FloatArrayF< 6 > &strain) {
        FloatArray viscoStress;
        rheoMat->giveRealStressVector(viscoStress, rChGP, strain, tStep);
        return FloatArrayF< 6 >(viscoStress);
    };

    // The creep stress is linear in the strain: creepStress = undamagedStress - creepStiffness * damageStrain
    const auto undamagedStress = computeCreepStress(reducedStrain);
    const double probe = 1.e-4;
    auto probeStrain = reducedStrain;
    for ( int i = 1; i <= 6; i++ ) {
        probeStrain.at(i) -= probe;
    }
    const auto probeStress = computeCreepStress(probeStrain);

    FloatArrayF< 6 >compliance; // 1 - creepStiffness / stiffness
    for ( int i = 1; i <= 6; i++ ) {
        compliance.at(i) = stiffness.at(i) > 0. ? 1. - ( undamagedStress.at(i) - probeStress.at(i) ) / ( probe * stiffness.at(i) ) : 0.;
    }

    // strain of the damage model for which its stress is equal to the creep stress
    auto computeQuasiStrain = [ & ](double omega) {
        FloatArrayF< 6 >strain;
        for ( int i = 1; i <= 6; i++ ) {
            strain.at(i) = stiffness.at(i) > 0. ? undamagedStress.at(i) / ( stiffness.at(i) * ( 1. - compliance.at(i) * omega ) ) : reducedStrain.at(i);
        }
        if ( this->closureStress > 0. && undamagedStress.at(1) < 0. ) {
            // inverse of the closure law
            const double factor = compliance.at(1) * omega;
            const double s = undamagedStress.at(1);
            if ( s <= -this->closureStress * ( 1. - 0.5 * factor ) ) {
                strain.at(1) = ( s - 0.5 * factor * this->closureStress ) / stiffness.at(1);
            } else {
                strain.at(1) = 2. * s / ( 1. - factor + sqrt( ( 1. - factor ) * ( 1. - factor ) - 2. * factor * s / this->closureStress ) ) / stiffness.at(1);
            }
        }
        return strain;
    };

    // damage obtained from the strain which belongs to the given damage
    FloatArrayF< 6 >quasiReducedStrain;
    auto evaluateDamage = [ & ](double omega) {
        quasiReducedStrain = computeQuasiStrain(omega);
        LatticeDamage :: performDamageEvaluation(gp, quasiReducedStrain);
        return status->giveTempDamage();
    };

    // the solution lies between the damage of the last step and complete damage
    double lower = status->giveDamage();
    double omega = evaluateDamage(lower);
    if ( omega > lower ) {
        double upper = 1.;
        for ( int nite = 0; nite < 200 && upper - lower > 1.e-15; nite++ ) {
            // fixed point iteration, with bisection if it is slow
            const double trial = ( nite % 3 == 2 || omega <= lower || omega >= upper ) ? 0.5 * ( lower + upper ) : omega;
            omega = evaluateDamage(trial);
            if ( omega == trial ) {
                break;
            } else if ( omega > trial ) {
                lower = trial;
            } else {
                upper = trial;
            }
        }
    }

    // damage strain, based on the same stiffness as the stress
    FloatArrayF< 6 >damageStrain = omega * quasiReducedStrain;
    if ( this->closureStress > 0. ) {
        damageStrain.at(1) = omega * this->computeDamagedPart( stiffness.at(1) * quasiReducedStrain.at(1) ) / stiffness.at(1);
    }
    status->letTempDamageLatticeStrainBe(damageStrain);

    auto tempStress = computeCreepStress(reducedStrain - damageStrain);

    double error = 0.;
    for ( int i = 1; i <= 6; i++ ) {
        error = max( error, fabs( stiffness.at(i) * ( quasiReducedStrain.at(i) - damageStrain.at(i) ) - tempStress.at(i) ) );
    }
    if ( error > 1.e-6 * this->eNormalMean * this->e0Mean + 1.e-8 * norm(undamagedStress) ) {
        OOFEM_WARNING("Stress error %e between viscoelastic and damage part in element %d", error, gp->giveElement()->giveNumber() );
    }

    // fluid pressure acts on the solid only if the material is saturated
    tempStress.at(1) += this->computeCoupledFluidStress(gp);

    status->letTempLatticeStrainBe(totalStrain);
    status->letTempLatticeStressBe(tempStress);
    status->letTempReducedLatticeStrainBe(quasiReducedStrain);

    return tempStress;
}



FloatMatrixF< 6, 6 >
LatticeDamageViscoelastic :: give3dLatticeStiffnessMatrix(MatResponseMode rmode,
                                                          GaussPoint *gp,
                                                          TimeStep *tStep) const
{
    LatticeDamageViscoelasticStatus *status = static_cast< LatticeDamageViscoelasticStatus * >( this->giveStatus(gp) );
    GaussPoint *slaveGp;


    // get status of the slave viscoelastic material
    slaveGp = status->giveSlaveGaussPointVisco();
    // get viscoelastic material
    RheoChainMaterial *rheoMat = static_cast< RheoChainMaterial * >( domain->giveMaterial(this->viscoMat) );

    this->passCoupledHumidity(rheoMat, slaveGp, gp);
    double Eincr = rheoMat->giveEModulus(slaveGp, tStep);

    auto answer = LatticeLinearElastic :: give3dLatticeStiffnessMatrix(ElasticStiffness, gp, tStep);

    answer *= ( Eincr / this->eNormalMean );

    if ( rmode == ElasticStiffness ) {
        return answer;
    } else if ( ( rmode == SecantStiffness ) || ( rmode == TangentStiffness ) ) {
        const double omega = min(status->giveTempDamage(), 0.99999);
        const double elasticNormal = answer.at(1, 1);
        answer *= ( 1. - omega );
        if ( this->closureStress > 0. ) {
            // tangent of the closure law in series with the creep strain, for constant damage
            const double ratio = Eincr / this->eNormalMean;
            const double effectiveStress = elasticNormal / ratio * status->giveTempReducedLatticeStrain().at(1);
            const double reduction = 1. - omega * this->computeDDamagedPart(effectiveStress);
            answer.at(1, 1) = elasticNormal * reduction / ( ratio + ( 1. - ratio ) * reduction );
        }
        return answer;
    } else {
        OOFEM_ERROR("Unsupported stiffness mode\n");
        return answer;
    }
}

FloatMatrixF< 3, 3 >
LatticeDamageViscoelastic :: give2dLatticeStiffnessMatrix(MatResponseMode rmode,
                                                          GaussPoint *gp,
                                                          TimeStep *tStep) const
{
    LatticeDamageViscoelasticStatus *status = static_cast< LatticeDamageViscoelasticStatus * >( this->giveStatus(gp) );
    GaussPoint *slaveGp;


    // get status of the slave viscoelastic material
    slaveGp = status->giveSlaveGaussPointVisco();
    // get viscoelastic material
    RheoChainMaterial *rheoMat = static_cast< RheoChainMaterial * >( domain->giveMaterial(this->viscoMat) );

    this->passCoupledHumidity(rheoMat, slaveGp, gp);
    double Eincr = rheoMat->giveEModulus(slaveGp, tStep);

    auto answer = LatticeLinearElastic :: give2dLatticeStiffnessMatrix(ElasticStiffness, gp, tStep);

    answer *= ( Eincr / this->eNormalMean );

    if ( rmode == ElasticStiffness ) {
        return answer;
    } else if ( ( rmode == SecantStiffness ) || ( rmode == TangentStiffness ) ) {
        const double omega = min(status->giveTempDamage(), 0.99999);
        const double elasticNormal = answer.at(1, 1);
        answer *= ( 1. - omega );
        if ( this->closureStress > 0. ) {
            // tangent of the closure law in series with the creep strain, for constant damage
            const double ratio = Eincr / this->eNormalMean;
            const double effectiveStress = elasticNormal / ratio * status->giveTempReducedLatticeStrain().at(1);
            const double reduction = 1. - omega * this->computeDDamagedPart(effectiveStress);
            answer.at(1, 1) = elasticNormal * reduction / ( ratio + ( 1. - ratio ) * reduction );
        }
        return answer;
    } else {
        OOFEM_ERROR("Unsupported stiffness mode\n");
        return answer;
    }
}



int
LatticeDamageViscoelastic :: giveIPValue(FloatArray &answer,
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
        LatticeDamageViscoelasticStatus *status = static_cast< LatticeDamageViscoelasticStatus * >( this->giveStatus(gp) );

        RheoChainMaterial *rheoMat = static_cast< RheoChainMaterial * >( domain->giveMaterial(this->viscoMat) );
        return rheoMat->giveIPValue(answer, status->giveSlaveGaussPointVisco(), type, tStep);
    }

    return LatticeDamage :: giveIPValue(answer, gp, type, tStep);
}


int LatticeDamageViscoelastic :: checkConsistency()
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

    return FEMComponent :: checkConsistency();
}


LatticeDamageViscoelasticStatus :: LatticeDamageViscoelasticStatus(GaussPoint *g) :
    LatticeDamageStatus(g), slaveGpVisco(std :: make_unique< GaussPoint >(gp->giveIntegrationRule(), 0, gp->giveNaturalCoordinates(), 0., gp->giveMaterialMode() ) )
{}


void
LatticeDamageViscoelasticStatus :: initTempStatus()
{
    LatticeDamageStatus :: initTempStatus();

    // at this point rheomat :: giveStatus (viscoGP) has to be called first
    RheoChainMaterialStatus *rheoStatus = static_cast< RheoChainMaterialStatus * >( this->giveSlaveGaussPointVisco()->giveMaterialStatus() );

    rheoStatus->initTempStatus();
}


void
LatticeDamageViscoelasticStatus :: printOutputAt(FILE *file, TimeStep *tStep) const
{
    LatticeDamageStatus :: printOutputAt(file, tStep);
    fprintf(file, "\nViscoelastic material:");

    this->giveSlaveGaussPointVisco()->giveMaterialStatus()->printOutputAt(file, tStep);

    fprintf(file, "\n");
}


void
LatticeDamageViscoelasticStatus :: updateYourself(TimeStep *tStep)
{
    this->giveSlaveGaussPointVisco()->giveMaterialStatus()->updateYourself(tStep);

    LatticeDamageStatus :: updateYourself(tStep);
}

void
LatticeDamageViscoelasticStatus :: saveContext(DataStream &stream, ContextMode mode)
{
    // save parent class status
    LatticeDamageStatus :: saveContext(stream, mode);

    this->giveSlaveGaussPointVisco()->giveMaterialStatus()->saveContext(stream, mode);
}

void
LatticeDamageViscoelasticStatus :: restoreContext(DataStream &stream, ContextMode mode)
{
    // read parent class status
    LatticeDamageStatus :: restoreContext(stream, mode);

    this->giveSlaveGaussPointVisco()->giveMaterialStatus()->restoreContext(stream, mode);
}
}     // end namespace oofem
