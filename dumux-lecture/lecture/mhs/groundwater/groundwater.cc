// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 *
 * \brief Groundwater exercise simulating a two-dimensional stationary one-phase problem with a
 * cell-centered finite volume method. The user interface is modifying the input file.
 */

#include <config.h>

#include <ctime>
#include <iostream>

#include <dune/common/float_cmp.hh>
#include <dune/common/parallel/mpihelper.hh>
#include <dune/common/timer.hh>
#include <dune/grid/io/file/vtk.hh>

#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/pdesolver.hh>

#include <dumux/common/properties.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/dumuxmessage.hh>
#include <dumux/common/initialize.hh>

#include <dumux/io/vtkoutputmodule.hh>
#include <dumux/io/grid/gridmanager_yasp.hh>

#include <dumux/discretization/method.hh>

#include <dumux/assembly/fvassembler.hh>

#include "groundwaterproperties.hh"
#include "groundwaterproblem.hh"


int main(int argc, char** argv)
{
    using namespace Dumux;

    using TypeTag = Properties::TTag::GroundwaterProblemTypeTag;

    // initialize Dumux (parallel helpers)
    // always call this before any other code
    Dumux::initialize(argc, argv);

    // get an instance of the MPI helper
    const auto& mpiHelper = Dune::MPIHelper::instance();

    // print dumux start message
    if (mpiHelper.rank() == 0)
        DumuxMessage::print(/*firstCall=*/true);

    ////////////////////////////////////////////////////////////
    // parse the command line arguments and input file
    ////////////////////////////////////////////////////////////

    // parse command line arguments
    Parameters::init(argc, argv);

    //////////////////////////////////////////////////////////////////////
    // try to create a grid (from the given grid file or the input file)
    /////////////////////////////////////////////////////////////////////
    using Grid = GetPropType<TypeTag, Properties::Grid>;
    GridManager<Grid> gridManager;
    gridManager.init();

    // we compute on the leaf grid view
    const auto& leafGridView = gridManager.grid().leafGridView();

    // start timer
    Dune::Timer timer;

    // create the finite volume grid geometry
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    auto gridGeometry = std::make_shared<GridGeometry>(leafGridView);

    // the problem (boundary conditions)
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    auto problem = std::make_shared<Problem>(gridGeometry);
    problem->computePointSourceMap();

    // the solution vector
    using SolutionVector = GetPropType<TypeTag, Properties::SolutionVector>;
    SolutionVector x(gridGeometry->numDofs());

    // the grid variables
    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    auto gridVariables = std::make_shared<GridVariables>(problem, gridGeometry);
    gridVariables->init(x);

    // initialize the vtk output module
    constexpr bool isDiamond = GridGeometry::discMethod == DiscretizationMethods::fcdiamond;
    const auto mode = isDiamond ? Dune::VTK::nonconforming : Dune::VTK::conforming;
    using VTKOut = VtkOutputModule<GridVariables, SolutionVector>;
    VTKOut vtkWriter(*gridVariables, x, problem->name(), "", mode);
    using VelocityOutput = GetPropType<TypeTag, Properties::VelocityOutput>;
    const auto velocityOutput = std::make_shared<VelocityOutput>(*gridVariables);
    vtkWriter.addVelocityOutput(velocityOutput);
    using IOFields = GetPropType<TypeTag, Properties::IOFields>;
    IOFields::initOutputModule(vtkWriter); // Add model specific output fields
    vtkWriter.write(0.0);

    // create assembler & linear solver
    using LocalResidual = GetPropType<TypeTag, Properties::LocalResidual>; // discrete equation
    using Assembler = FVAssembler<TypeTag, DiffMethod::numeric, /*implicit=*/true, LocalResidual>;
    auto assembler = std::make_shared<Assembler>(problem, gridGeometry, gridVariables);

    using LinearSolver =
        SSORCGIstlSolver<LinearSolverTraits<GridGeometry>,LinearAlgebraTraitsFromAssembler<Assembler>>;
    auto linearSolver = std::make_shared<LinearSolver>();

    // Solve the linear problem:
    LinearPDESolver solver(assembler, linearSolver);
    solver.solve(x);

    // output result to vtk
    vtkWriter.write(1.0);

    timer.stop();

    // calculate velocity field
    using GridView = typename GetPropType<TypeTag, Properties::GridGeometry>::GridView;
    using ResolutionVector = typename Dune::FieldVector<int, GridView::dimension>;
    using VelocityVector = typename VelocityOutput::VelocityVector;
    const auto numCells = getParam<ResolutionVector>("Grid.Cells");
    VelocityVector velocity;
    velocity.resize(numCells[0] * numCells[1]);

    auto fvGeometry = localView(*gridGeometry);
    auto elemVolVars = localView(gridVariables->curGridVolVars());
    auto elemFluxVarsCache = localView(gridVariables->gridFluxVarsCache());
    for (const auto& element : elements(leafGridView))
    {
        fvGeometry.bind(element);
        elemVolVars.bind(element, fvGeometry, x);
        elemFluxVarsCache.bind(element, fvGeometry, elemVolVars);
        velocityOutput->calculateVelocity(velocity, element, fvGeometry, elemVolVars, elemFluxVarsCache, 0);
    }

    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using GridView = typename GetPropType<TypeTag, Properties::GridGeometry>::GridView;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    static constexpr int dimWorld = GridView::dimensionworld;
    using GlobalPosition = Dune::FieldVector<Scalar,dimWorld>;
    static constexpr int pressureIdx = 0;
    const auto domainSize = getParam<GlobalPosition>("Grid.UpperRight");
    Scalar zmax, zmin;
    zmax=x[0][pressureIdx]/(FluidSystem::density(0.0,0.0)*9.81);
    zmin=x[0][pressureIdx]/(FluidSystem::density(0.0,0.0)*9.81);

    for (int i = 0; i < x.size(); i++)
    {
        Scalar currentHead= x[i][pressureIdx]/(FluidSystem::density(0.0,0.0)*9.81);
        zmax = std::max(currentHead,zmax);
        zmin = std::min(currentHead,zmin);
    }

    std::ofstream dataFile;
    dataFile.open("dumux-out.vgfc");
    dataFile << "Gridplot" << std::endl;
    dataFile << "## This is a DuMuX output for the ViPLab Graphics driver. \n";
    dataFile << "## This output file was generated at " << __TIME__ <<", "<< __DATE__<< "\n";
    dataFile << "# range boxed\n" ;
    dataFile << "# x-range 0 "<< domainSize[0] << "\n" ;
    dataFile << "# y-range 0 "<< domainSize[1] << "\n" ;
    dataFile << "# x-count " << numCells[0] << "\n" ;
    dataFile << "# y-count " << numCells[1] << "\n" ;

    dataFile << "# scale 1 1 1\n";

    dataFile << "# min-color 255 0 0\n";
    dataFile << "# max-color 0 0 255\n";
    dataFile << "# time 0 \n" ;
    dataFile << "# label piezometric head \n";

    for (int i = 0; i< numCells[1]; i++)
    {
        for (int j = 0; j < numCells[0]; j++)
        {
            int currentIdx = i*numCells[0]+j;
            dataFile << x[currentIdx][pressureIdx]/(FluidSystem::density(0.0,0.0)*9.81);
            if(j != numCells[0]-1) // all but last entry
                dataFile << " ";
            else // write the last entry
                dataFile << "\n";
        }
    }
    dataFile.close();

    //Textoutput:
    std::cout << "         x          y          h           v_x           v_y"<<std::endl;
    std::cout << "------------------------------------------------------------"<<std::endl;

    std::ofstream contourFile;
    contourFile.open("contourfile.txt");
    contourFile << "x,y,h,v_x,v_y" << std::endl;

    for (const auto& element : elements(leafGridView))
    {
        int cellIndex = gridGeometry->elementMapper().index(element);

        Scalar v_x, v_y, piezo, pos_x, pos_y;
        v_x = velocity[cellIndex][0];
        v_y = velocity[cellIndex][1];

        if (std::abs(v_x) < 1e-17) v_x = 0;
        if (std::abs(v_y) < 1e-17) v_y = 0;

        piezo = x[cellIndex][pressureIdx]/(FluidSystem::density(0.0,0.0)*9.81);
        pos_x = element.geometry().center()[0];
        pos_y = element.geometry().center()[1];

        printf("%10.4g %10.4g %10.4g %13.4g %13.4g\n", pos_x, pos_y, piezo, v_x, v_y);

        contourFile << std::setprecision(15) << pos_x << "," << pos_y << "," << piezo << "," << v_x << "," << v_y << std::endl;
    }

    const auto& comm = Dune::MPIHelper::getCommunication();
    if (mpiHelper.rank() == 0)
        std::cout << "Simulation took " << timer.elapsed() << " seconds on "
                  << comm.size() << " processes.\n"
                  << "The cumulative CPU time was " << timer.elapsed()*comm.size() << " seconds.\n";

    if (mpiHelper.rank() == 0)
        Parameters::print();

    return 0;

}
