tmp<fv::convectionScheme<scalar>> mvConvection
(
    fv::convectionScheme<scalar>::New
    (
        mesh,
        fields,
        phi,
        mesh.divScheme("div(phi,Yi_h)")
    )
);

{
    reaction->correct();
    Qdot = reaction->Qdot();

    // Sum of all solved, non-inert species
    volScalarField Yt
    (
        IOobject
        (
            "Yt",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0)
    );

    // Solve each active, non-inert species equation
    forAll(Y, i)
    {
        if (i != inertIndex && composition.active(i))
        {
            volScalarField& Yi = Y[i];

            fvScalarMatrix YiEqn
            (
                fvm::ddt(rho, Yi)
              + mvConvection->fvmDiv(phi, Yi)
              - fvm::laplacian(turbulence->muEff(), Yi)
             ==
                reaction->R(Yi)
              + fvOptions(rho, Yi)
            );

            YiEqn.relax();

            fvOptions.constrain(YiEqn);

            YiEqn.solve("Yi");

            fvOptions.correct(Yi);
        }
    }

    // Make solved species nonnegative and ensure their sum does not exceed 1.
    // If their sum is greater than 1 in a cell, scale them proportionally.
    forAll(Y[0], celli)
    {
        scalar sumY = 0;

        forAll(Y, i)
        {
            if (i != inertIndex && composition.active(i))
            {
                Y[i][celli] = max(Y[i][celli], scalar(0));
                sumY += Y[i][celli];
            }
        }

        if (sumY > scalar(1))
        {
            const scalar scale = scalar(1)/sumY;

            forAll(Y, i)
            {
                if (i != inertIndex && composition.active(i))
                {
                    Y[i][celli] *= scale;
                }
            }

            sumY = scalar(1);
        }

        // The inert species is the remainder, so total mass fraction is 1.
        Y[inertIndex][celli] = scalar(1) - sumY;
    }

    // Update boundary values after changing internal cell values.
    forAll(Y, i)
    {
        if (i == inertIndex || composition.active(i))
        {
            Y[i].correctBoundaryConditions();
        }
    }
}
