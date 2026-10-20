/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author(s)
     \\/     M anipulation  |
-------------------------------------------------------------------------------
                            | Copyright (C) 2020-2023 Oleg Rogozin
-------------------------------------------------------------------------------
License
    This file is part of slmMeltPoolFoam.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "incompressibleGasMetalMixture.H"

#include "fvc.H"
#include "constants.H"
#include "wallFvPatch.H"

#include "generateGeometricField.H"
#include "updateGeometricField.H"
#include "geometricUniformField.H"

#include "fvcSmooth.H"
#include "surfaceForces.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(incompressibleGasMetalMixture, 0);

    defineTemplateTypeNameAndDebugWithName
    (
        gasMetalThermalProperties<incompressibleGasMetalMixture>,
        "incompressibleGasMetalThermalProperties",
        0
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::incompressibleGasMetalMixture::incompressibleGasMetalMixture
(
    const volVectorField& U,
    const surfaceScalarField& phi
)
:
    immiscibleIncompressibleTwoPhaseMixture(U, phi),
    gasMetalThermalProperties(U.mesh(), *this),
    surfForcesPtr_(autoPtr<surfaceForces>::New(alphaM_,phi,U,*this)),
    sigmaPtr_(Function1<scalar>::New("sigma", this->subDict("sigma"), &U.mesh())),
    mushyCoeff_("mushyCoeff", dimDensity/dimTime, *this),
    qMushyCoeff_("qMushyCoeff", dimless, *this),
    Tcritical_("Tcritical", dimTemperature, thermo().subDict("metal")),
    metalDict_(subDict("metal")),
    quasiIncompressible_(metalDict_.getOrDefault("quasiIncompressible", false)),
    momentumRedistribution_(metalDict_.getOrDefault("momentumRedistribution", false)),
    evaporationConsidered_(metalDict_.getOrDefault("evaporationConsidered", true)),
    surfTempCorrection_(metalDict_.getOrDefault("surfTempCorrection", false)),
    Tsurf_
    (
    IOobject
    (
        "Tsurf",
        U.mesh().time().timeName(),
        U.mesh(),
        IOobject::READ_IF_PRESENT,
        writeAllFields_ ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    T()  // initial copy of T
    ),
    rhoJump_(rho1_.value() - metalDict_.get<scalar>("rhoSolid")),
    initialMass_("initialMass", dimMass, 0),
    tauCorr_("tauCorr",dimTime, metalDict_.get<scalar>("tauCorr")),
    rhoM_(volScalarField::New("rhoM", U.mesh(), rho1_)),
    divPhi_(volScalarField::New("divPhi", U.mesh(), dimensionedScalar(inv(dimTime))))

{
    const scalar Tmelting = thermo().Tmelting().value();
    updateRhoM();
    initialMass_ = fvc::domainIntegrate(rhoM_*alphaM_);

    Info<< "Transport properties:" << endl
        << " -- Surface tension at Tmelting = " << sigmaPtr_->value(Tmelting) << endl
        << " -- Marangoni coefficient at Tmelting = " << dSigmaDT(Tmelting) << endl
        << " -- Gas density = " << rho2_.value() << endl
        << " -- Mass in metal = " << initialMass_ .value()  << endl;

    // Need for DDt in divPhi()
    T().oldTime();
    // Need for the transient sub-cell layer in updateTsurf()
    Tsurf_.oldTime();
    liquidFraction().oldTime();
    liquidFractionInMetal().oldTime();

    scalar beta = thermo().betaLiquid().value();

    if (!quasiIncompressible_ && (mag(rhoJump_) + mag(beta)) > VSMALL) {
        FatalError <<
            "Mismatch between quasi-incompressible mode and densities difference." << nl
            << "Liquid metal density at Tmeltinqg = " << rhoM(Tmelting, Tmelting, 1) << nl
            << "Solid metal density at Tmelting = " << rhoM(Tmelting, Tmelting, 0) << nl
            << "Thermal expansion coefficient betta = " << beta
            << exit(FatalError);
    }
    
   // if (!thermo().equalAlpha(Tmelting + 1000) && surfTempCorrection_)
   // {
   //     FatalErrorInFunction
   //         << "Gas and liquid metal thermal diffusivities differ at T = " << Tmelting + 1000 
   //         << " , but correction is turned on"
   //         << exit(FatalError);
   // }

    Info<< " -- Liquid metal density at " << Tmelting + 1000 << " = "
        << rhoM(Tmelting, Tmelting + 1000, 1) << endl
        << " -- Liquid metal density at Tmelting = " << rhoM(Tmelting, Tmelting, 1) << endl
        << " -- Solid metal density at Tmelting = " << rhoM(Tmelting, Tmelting, 0) << endl
        << " -- Solid metal density at " << Tmelting - 1000 << " = "
        << rhoM(Tmelting, Tmelting - 1000, 0) << endl;

    // Activate auto-writing of additional fields
    if (writeAllFields_)
    {
        // nu_ is defined in incompressibleTwoPhaseMixture
        nu_.writeOpt() = IOobject::AUTO_WRITE;
        divPhi_.writeOpt() = IOobject::AUTO_WRITE;
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::incompressibleGasMetalMixture::dSigmaDT(scalar T) const
{
    // Function1 does not support derivatives; therefore, we compute them manually
    const scalar dT = ROOTSMALL;

    return (sigmaPtr_->value(T+dT) - sigmaPtr_->value(T-dT))/2/dT;
}


Foam::tmp<Foam::volScalarField> Foam::incompressibleGasMetalMixture::dSigmaDT() const
{
    return generateGeometricField<volScalarField>
    (
        "dSigmaDT",
        T().mesh(),
        dimEnergy/dimArea/dimTemperature,
        [this](scalar T)
        {
            return dSigmaDT(T);
        },
        T()
    );
}


Foam::scalar Foam::incompressibleGasMetalMixture::rhoM(scalar Tm, scalar T, scalar phi) const
{
    scalar beta = thermo().betaLiquid().value();
    return rho1_.value() - (1 - phi)*rhoJump_ + rho1_.value()*phi*beta*(T - Tm);
}

Foam::scalar Foam::incompressibleGasMetalMixture::patchsFlowRate() const
{
	scalar totalFlux = 0;
	forAll(phi_.mesh().boundary(), patchID)
	{
		if (isA<wallFvPatch>(phi_.mesh().boundary()[patchID]))
		{ totalFlux += gSum(rhoM_.boundaryField()[patchID]
				      *alphaM_.boundaryField()[patchID]
				      *phi_.boundaryField()[patchID]);
		}
	}

	return totalFlux;
}

void Foam::incompressibleGasMetalMixture::updateRhoM()
{
    const scalar Tm = thermo().Tmelting().value();

    updateGeometricField<volScalarField>
    (
        rhoM_, [this, Tm](scalar& f, scalar T, scalar phi)
        {
            f = rhoM(Tm, T, phi);
        },
        T(), liquidFractionInMetal()
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
Foam::tmp<Foam::surfaceScalarField> Foam::incompressibleGasMetalMixture::surfaceTensionForce()
{
    // sigma(T) is fully defined by the sigma Function1 in transportProperties
    // (e.g. a clamped table); no additional temperature mask is applied
    return surfForcesPtr_->surfaceTensionForce();
}


Foam::tmp<Foam::volVectorField> Foam::incompressibleGasMetalMixture::marangoniForce() const
{
    const volVectorField normal(fvc::reconstruct(surfForcesPtr_->nHatf()));
    const volTensorField I_nn(tensor::I - sqr(normal));

    const volVectorField& gradAlphaM = gasMetalThermalProperties::gradAlphaM();
    const volVectorField& gradT = gasMetalThermalProperties::gradT();

    // This is an alternative formula:
    //  gradT = TPrimeEnthalpy()*fvc::grad(h_) + TPrimeMetalFraction()*gradAlphaM;

    // dSigmaDT() follows the sigma Function1: zero wherever sigma is constant
    return dSigmaDT()*(gradT & I_nn)*mag(gradAlphaM);
}


Foam::tmp<Foam::volScalarField> Foam::incompressibleGasMetalMixture::solidPhaseDamping() const
{
    return mushyCoeff_*alphaM_
        *sqr(alphaM_ - liquidFraction())/(sqr(liquidFraction()) + qMushyCoeff_);
}

void Foam::incompressibleGasMetalMixture::updateTsurf()
{
    // Field-based sub-cell reconstruction of the surface temperature.
    //
    // Every laser-heated cell of the interface band recovers the surface
    // temperature from its cell average by inverting the sub-cell energy
    // balance (notes.tex, eq. Ts_implicit, per-cell form)
    //
    //     Ts = T + d/kappaM*(qLoc - qEvap(Ts)),
    //
    // where
    //   w    = the cell's dimensionless share of the band deposit,
    //          Qvol*L = w*qLoc: alpha in the interface cell (the geometric
    //          split of rayTracing), R*|grad(alphaM)|*L ~ 1 - alpha_int in
    //          the full-metal cell below it;
    //   qLoc = Qvol*L/w is the full locally absorbed flux;
    //   d    = distance from the surface to the centre of the cell's metal
    //          part: alpha*L/2 in the interface cell, (3/2 - w)*L below it.
    //
    // qEvap is exponential in Ts, so the implicit equation is solved by
    // Newton, performed on whole fields at once; f' = 1 + C*dqEvap/dT >= 1
    // makes the iteration monotone from Ts = max(previous Tsurf, T).

    if (!surfTempCorrection_)
    {
        Tsurf_ = T();
        Tsurf_.correctBoundaryConditions();
        return;
    }

    using constant::mathematical::twoPi;
    using constant::mathematical::pi;
    using constant::physicoChemical::R;

    const fvMesh& mesh = phi_.mesh();

    // Volumetric laser source and evaporation parameters (must exist)
    const volScalarField& Qvol =
        mesh.lookupObject<volScalarField>("laserHeatSource");
    const IOdictionary& problemProperties =
        mesh.lookupObject<IOdictionary>("problemProperties");
    const dimensionedScalar ambientPressure("ambientPressure", problemProperties);
    const scalar evaporationCoeff(problemProperties.get<scalar>("evaporationCoeff"));

    // Scalar coefficients of qEvap(Ts) = qEvapCoeff*pVap(Ts)/sqrt(Ts)
    // (the flux formula matches evaporativeCooling in hEqn.H)
    const scalar p0 = ambientPressure.value();
    const scalar M = thermo_.metalM().value();
    const scalar Hvap = thermo_.Hvapour().value();
    const scalar Tboil = thermo_.Tboiling().value();
    const scalar Tcrit = Tcritical_.value();
    const scalar MHvapByR = M*Hvap/R.value();
    const scalar qEvapCoeff = evaporationCoeff*Hvap*sqrt(M/(twoPi*R.value()));

    // Cell-level fields of the reconstruction
    const volScalarField kappaMField
    (
        thermo_.kappa(T(), liquidFraction(), geometricUniformField<scalar>(0))
    );
    const scalarField& kappaM = kappaMField.primitiveField();
    const scalarField& alpha = alpha1().primitiveField();
    const scalarField& Q = Qvol.primitiveField();
    const scalarField& Tcell = T().primitiveField();

    const scalar alphaTol = 1e-4;

    // NB: cbrt(V) is the cell size across the interface only for
    // near-isotropic cells -- keep the interface band uniformly refined
    const scalarField L(cbrt(mesh.V().field()));

    // 1 in the cells containing the surface, 0 in the full-metal cells
    const scalarField isInterface(pos(1 - alphaTol - alpha));

    // Share of the band deposit carried by the cell, w, such that
    // Qvol*L = w*qLoc.  The cell containing the surface absorbs its own
    // metal fraction alpha of the local flux (exactly how rayTracing
    // splits the deposit; gradAlpha agrees to O(rhoCpGas/rhoCpMetal)).
    // The full-metal cell below carries the remainder 1 - alpha_int of the
    // interface cell above it, which is not known locally and is estimated
    // by the hEqn.H band weight R*|grad(alphaM)|*L of the cell itself.
    const scalarField wBelow
    (
        surfaceHeatSourceRedistribution().primitiveField()
       *mag(gradAlphaM())().primitiveField()*L
    );

    // Unlike alpha in the interface cell (which Qvol is deposited exactly
    // proportional to, so it cancels out of qLoc regardless of magnitude),
    // wBelow is a *local estimate* uncorrelated with the cell's own Qvol.
    // On curved/under-resolved interfaces (unlike the flat quasi1D
    // benchmark) a ray can deposit into a cell where this estimate
    // collapses near the alphaTol floor while Qvol stays finite, blowing
    // up qLoc = Qvol*L/w by orders of magnitude and sending the Newton
    // iterate to a non-physical Ts.  Gate the correction off for cells
    // where the estimate is not physically resolved instead of dividing
    // by noise; a genuine band cell has wBelow = O(0.1-1) (Stage 3 sweeps,
    // including the face-aligned alpha = 1 case, all sit >= 0.5).
    const scalar wBelowMin = 1e-2;
    const scalarField belowReliable(pos(wBelow - wBelowMin));

    const scalarField w
    (
        min(max(isInterface*alpha + (1 - isInterface)*wBelow, alphaTol), 1.0)
    );

    const scalarField d((isInterface*0.5*alpha + (1 - isInterface)*(1.5 - w))*L);
    const scalarField qLoc(Q*L/w);
    const scalarField C
    (
        (isInterface + (1 - isInterface)*belowReliable)*d/max(kappaM, SMALL)
    );

    // Transient sub-cell layer: the excess theta = Ts - T does not jump to its
    // quasi-steady value C*(qLoc - qEvap) but relaxes towards it on the
    // diffusion time of the layer d,
    //     tau = pi*d^2/(4*a),  a = kappaM/(rhoM*CpM),
    // the time a semi-infinite solid under constant flux q needs to reach
    // q*d/kappa at the surface.  Backward Euler with beta = dt/tau,
    //     theta = (theta0 + beta*C*(qLoc - qEvap(Ts)))/(1 + beta),
    // leaves the Newton below unchanged with T -> Tbase and C -> Ceff;
    // beta >> 1 recovers the quasi-steady balance.  theta0 comes from the
    // old-time fields, so the update does not depend on how many times per
    // step updateTsurf() is called.
    const volScalarField CpMField
    (
        thermo_.Cp(T(), liquidFraction(), geometricUniformField<scalar>(0))
    );
    const scalarField rhoCpM(rhoM_.primitiveField()*CpMField.primitiveField());
    const scalarField tau(pi*sqr(d)*rhoCpM/(4*max(kappaM, SMALL)));
    const scalarField beta(mesh.time().deltaTValue()/max(tau, VSMALL));
    const scalarField Ceff(C*beta/(1 + beta));
    const scalarField theta0
    (
        Tsurf_.oldTime().primitiveField() - T().oldTime().primitiveField()
    );
    const scalarField Tbase(Tcell + theta0/(1 + beta));

    // Newton iterations on the whole field; Ts <= Tcrit and pos0 keep f' >= 1
    // (above Tcrit pVap is capped, f' = 1 - 0.5*C*qEvap/Ts can drop to <= 0)
    scalarField Ts;

    if (evaporationConsidered_)
    {
        // clamp the seed too, in case a previous step left Tsurf_ corrupted
        Ts = min(max(max(Tsurf_.primitiveField(), Tcell), SMALL), Tcrit);

        for (label iter = 0; iter < 1; ++iter)
        {
            const scalarField pVap
            (
                p0*exp(MHvapByR*(1/Tboil - 1/min(Ts, Tcrit)))
            );
            const scalarField qEvap(qEvapCoeff*pVap/sqrt(Ts));
            const scalarField dqEvapdT
            (
                qEvap*(pos(Tcrit - Ts)*MHvapByR/sqr(Ts) - 0.5/Ts)
            );

            Ts -= (Ts - Tbase - Ceff*(qLoc - qEvap))/(1 + Ceff*dqEvapdT);

            // Defensive clamp: sqrt()/exp() above require Ts > 0, and the
            // Newton convexity proof (notes.tex) only holds below ~2e4 K;
            // a still-pathological C*qLoc (or any other edge case) must
            // not be allowed to push Ts outside that range and crash the
            // sqrt() on the next sweep.
            Ts = min(max(Ts, SMALL), Tcrit);
        }
    }
    else
    {
        Ts = Tbase + Ceff*qLoc;    // the balance is linear without evaporation
    }

    // Apply in the laser-heated band only, excluding (almost) pure gas cells
    const scalarField heated(pos(Q)*pos(alpha - alphaTol));

    Tsurf_.primitiveFieldRef() = heated*Ts + (1 - heated)*Tcell;
    Tsurf_.correctBoundaryConditions();
}

Foam::tmp<Foam::volScalarField> Foam::incompressibleGasMetalMixture::vapourPressure
(
    const dimensionedScalar& p0
) const
{
    using constant::physicoChemical::R;
    if (evaporationConsidered_)
    {
        const volScalarField& Teff = surfTempCorrection_ ? Tsurf_ : T();
        return
            p0*exp(thermo_.metalM()*thermo_.Hvapour()/R
           *(1/thermo_.Tboiling() - 1/min(Teff, Tcritical_)));
    }
    else
    {
        return 0*p0*T()/Tcritical_;
    }
}

Foam::tmp<Foam::surfaceScalarField>  Foam::incompressibleGasMetalMixture::momentumRedistributor(volScalarField& rho) const {

    Foam::tmp<Foam::surfaceScalarField> redistributor = 2.0*fvc::interpolate(rho/(rhoM_ + rho2_));

    return momentumRedistribution_ ? redistributor : (redistributor*0.0 + 1.0);
}


const Foam::volScalarField& Foam::incompressibleGasMetalMixture::divPhi()
{
    if (quasiIncompressible_) {
        const dimensionedScalar rhoJump("rhoJump", dimDensity, rhoJump_);
        const dimensionedScalar rhoLiq(thermo().rhoLiquid());
        const dimensionedScalar beta(thermo().betaLiquid());

        const dimensionedScalar meshVolume("meshVolume", dimVolume, gSum(phi_.mesh().V()));
        const scalar liquidFractionPart = liquidFraction().weightedAverage(phi_.mesh().Vsc()).value();
        const scalar SMALLVOLUME = 1e-5;

        const dimensionedScalar massChange = fvc::domainIntegrate(rhoM_*alphaM_) - initialMass_;
        const dimensionedScalar rhoCorr = massChange/((liquidFractionPart + SMALLVOLUME)*meshVolume);
        const dimensionedScalar dotRhoCorr = rhoCorr/tauCorr_;

        Info << "Density correction = " << rhoCorr.value() << endl;

        divPhi_ = alphaM_*(
                    - rhoJump*fvc::DDt(phi_, liquidFractionInMetal())
                    - liquidFractionInMetal()*beta*rhoLiq*fvc::DDt(phi_, T())
                    - liquidFractionInMetal()*dotRhoCorr
                    )/rhoM_;
    }

    return divPhi_;
}


void Foam::incompressibleGasMetalMixture::correct()
{
    // incompressibleTwoPhaseMixture -> nu
    // interfaceProperties -> K = curvature, nHatf
    immiscibleIncompressibleTwoPhaseMixture::correct();
    // gasMetalThermalProperties -> hAtMelting, gradAlphaM
    gasMetalThermalProperties::correct();
    surfForcesPtr_->correct();
}


void Foam::incompressibleGasMetalMixture::correctThermo()
{
    gasMetalThermalProperties::correctThermo();
    updateRhoM();
    updateTsurf();
}


// ************************************************************************* //
