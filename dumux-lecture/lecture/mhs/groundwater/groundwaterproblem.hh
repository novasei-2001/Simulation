// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 *
 * \brief The problem for the groundwater exercise (1p-stationary, finite volumes)
 */

#ifndef DUMUX_LECTURE_MHS_GROUNDWATER_PROBLEM_HH
#define DUMUX_LECTURE_MHS_GROUNDWATER_PROBLEM_HH

#include <dumux/common/properties.hh>
#include <dumux/common/parameters.hh>

#include <dumux/common/boundarytypes.hh>
#include <dumux/porousmediumflow/problem.hh>
namespace Dumux {
/*!
 * \brief  The problem for the groundwater exercise (incompressible 1p-stationary model)
 */
template<class TypeTag>
class GroundwaterProblem : public PorousMediumFlowProblem<TypeTag>
{
    using ParentType = PorousMediumFlowProblem<TypeTag>;
    using GridView = typename GetPropType<TypeTag, Properties::GridGeometry>::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
    using NeumannValues = NumEqVector;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename FVElementGeometry::SubControlVolume;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using BoundaryTypes = Dumux::BoundaryTypes<GetPropType<TypeTag, Properties::ModelTraits>::numEq()>;
    static constexpr int dimWorld = GridView::dimensionworld;
    using GlobalPosition = Dune::FieldVector<Scalar,dimWorld>;
    using ResolutionVector = typename Dune::FieldVector<int, GridView::dimension>;
    using PointSource = GetPropType<TypeTag, Properties::PointSource>;

    static constexpr double eps_ = 1e-6;

    struct BoundarySegment
    {
        Scalar from, to;
        bool neumann;
        Scalar value;
        std::size_t axis;

        bool inside(const GlobalPosition& globalPos)
        { return globalPos[axis] > from - eps_ && globalPos[axis] < to + eps_; }
    };

public:
    GroundwaterProblem(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    {
        FluidSystem::Component::setViscosity(0.001);
        FluidSystem::Component::setDensity(1000.0);

        // Read input parameters and write them into private variables
        domainSize_ = getParam<GlobalPosition>("Grid.UpperRight");
        const auto numCells = getParam<ResolutionVector>("Grid.Cells");

        // check input for too large grid size
        if (numCells[0]*numCells[1] > 10000)
        {
            std::cout << "Number of cells exceeds limit. Choose less than 10000 cells!\n";
            exit(2);
        }
        // check input for too small grid size
        if (numCells[0] < 2 || numCells[1] < 2)
        {
            std::cout << "Number of cells too low. Choose at least 2 cell in each direction!\n";
            exit(2);
        }

        // Read boundary conditions
        auto bc = getParam<std::vector<double>>("BoundaryConditions.Left");
        int NumberOfSegments = std::trunc(bc.size()/4);
        for (int segmentCount = 0; segmentCount < NumberOfSegments; segmentCount++)
        {
            BoundarySegment tempSegment;
            tempSegment.from = bc[segmentCount*4];
            tempSegment.to = bc[segmentCount*4+1];
            tempSegment.neumann = (bc[segmentCount*4+2]!=0);
            tempSegment.value = bc[segmentCount*4+3];
            boundaryConditions_[2].push_back(tempSegment);
        }
        bc = getParam<std::vector<double>>("BoundaryConditions.Right");
        NumberOfSegments = std::trunc(bc.size()/4);
        for (int segmentCount = 0; segmentCount < NumberOfSegments; segmentCount++)
        {
            BoundarySegment tempSegment;
            tempSegment.from = bc[segmentCount*4];
            tempSegment.to = bc[segmentCount*4+1];
            tempSegment.neumann = (bc[segmentCount*4+2]!=0);
            tempSegment.value = bc[segmentCount*4+3];
            boundaryConditions_[3].push_back(tempSegment);
        }
        bc = getParam<std::vector<double>>("BoundaryConditions.Bottom");
        NumberOfSegments = std::trunc(bc.size()/4);
        for (int segmentCount = 0; segmentCount < NumberOfSegments; segmentCount++)
        {
            BoundarySegment tempSegment;
            tempSegment.from = bc[segmentCount*4];
            tempSegment.to = bc[segmentCount*4+1];
            tempSegment.neumann = (bc[segmentCount*4+2]!=0);
            tempSegment.value = bc[segmentCount*4+3];
            boundaryConditions_[1].push_back(tempSegment);
        }
        bc = getParam<std::vector<double>>("BoundaryConditions.Top");
        NumberOfSegments = std::trunc(bc.size()/4);
        for (int segmentCount = 0; segmentCount < NumberOfSegments; segmentCount++)
        {
            BoundarySegment tempSegment;
            tempSegment.from = bc[segmentCount*4];
            tempSegment.to = bc[segmentCount*4+1];
            tempSegment.neumann = (bc[segmentCount*4+2]!=0);
            tempSegment.value = bc[segmentCount*4+3];
            boundaryConditions_[0].push_back(tempSegment);
        }
    }

    /*!
    * \name Problem parameters
    */
    // \{

    /*!
     * \brief Applies a vector of point sources which
     *        are possibly solution dependent.
     *
     * \param pointSources A vector of PointSource s that contain
              source values for all phases and space positions.
     *
     * For this method, the \a values method of the point source
     * has to return the absolute mass rate in untis
     * \f$ [ \textnormal{unit of conserved quantity} / s ] \f$.
     * Positive values mean that mass is created, negative ones mean that it vanishes.
     */
    void addPointSources(std::vector<PointSource>& pointSources) const
    {
        // Read sources
        auto sources = getParam<std::vector<Scalar>>("Source.Sources");
        unsigned int numSources = std::trunc(sources.size()/3);

        const Scalar density = FluidSystem::density(0.0,0.0);

        for (int sourceCount = 0; sourceCount < numSources; sourceCount++)
        {
            pointSources.push_back(
                    PointSource(GlobalPosition{sources[sourceCount*3],sources[sourceCount*3+1]},
                                {sources[sourceCount*3+2]*density}));
        }
    }

    // \}


    /*!
     * \name Boundary conditions
     */
    // \{

    /*!
     * \brief Returns the type of boundary condition.
     *        BC can be dirichlet (pressure) or neumann (flux).
     *
     * \param globalPos The position of the center of the finite volume
     */
    BoundaryTypes boundaryTypesAtPos(const GlobalPosition& globalPos) const
    {
        BoundaryTypes bcType;

        double coordinate = 0.0;
        int boundaryIndex = 0;
        // top boundary
        if (globalPos[1] > domainSize_[1] - eps_)
        {
            coordinate = globalPos[0];
            boundaryIndex = 0;
        }
        // bottom boundary
        if (globalPos[1] < eps_)
        {
            coordinate = globalPos[0];
            boundaryIndex = 1;
        }
        // left boundary
        if (globalPos[0] < eps_)
        {
            coordinate = globalPos[1];
            boundaryIndex = 2;
        }
        // right boundary
        if (globalPos[0] > domainSize_[0] - eps_)
        {
            coordinate = globalPos[1];
            boundaryIndex = 3;
        }

        for (unsigned int segmentCount = 0;
             segmentCount < boundaryConditions_[boundaryIndex].size();
             segmentCount++)
        {
            if ((boundaryConditions_[boundaryIndex][segmentCount].from < coordinate) &&
                    (coordinate < boundaryConditions_[boundaryIndex][segmentCount].to))
            {
                if (boundaryConditions_[boundaryIndex][segmentCount].neumann)
                    bcType.setAllNeumann();
                else
                    bcType.setAllDirichlet();
                return bcType;
            }
        }
        bcType.setAllNeumann();
        return bcType;
    }

    //! return Dirichlet conditions (pressure, [Pa])
    PrimaryVariables dirichletAtPos(const GlobalPosition &globalPos) const
    {
        PrimaryVariables values(0.0);

        double coordinate = 0;
        int boundaryIndex = 0;
        // top boundary
        if (globalPos[1] > domainSize_[1] - eps_)
        {
            coordinate = globalPos[0];
            boundaryIndex = 0;
        }
        // bottom boundary
        if (globalPos[1] < eps_)
        {
            coordinate = globalPos[0];
            boundaryIndex = 1;
        }
        // left boundary
        if (globalPos[0] < eps_)
        {
            coordinate = globalPos[1];
            boundaryIndex = 2;
        }
        // right boundary
        if (globalPos[0] > domainSize_[0] - eps_)
        {
            coordinate = globalPos[1];
            boundaryIndex = 3;
        }

        for (unsigned int segmentCount = 0;
             segmentCount < boundaryConditions_[boundaryIndex].size();
             segmentCount++)
        {
            if ((boundaryConditions_[boundaryIndex][segmentCount].from < coordinate) &&
                    (coordinate < boundaryConditions_[boundaryIndex][segmentCount].to))
            {
                values = boundaryConditions_[boundaryIndex][segmentCount].value*FluidSystem::density(0.0,0.0)*(9.81);
                return values;
            }
        }
        return values;
    }

    //! return Neumann conditions (flux, [kg/(m^2 s)])
    NeumannValues neumannAtPos(const GlobalPosition& globalPos) const
    {
        NeumannValues values(0.0);
        double coordinate = 0;
        int boundaryIndex = 0;
        // top boundary
        if (globalPos[1] > domainSize_[1] - eps_)
        {
            coordinate = globalPos[0];
            boundaryIndex = 0;
        }
        // bottom boundary
        if (globalPos[1] < eps_)
        {
            coordinate=globalPos[0];
            boundaryIndex = 1;
        }
        // left boundary
        if (globalPos[0] < eps_)
        {
            coordinate=globalPos[1];
            boundaryIndex = 2;
        }
        // right boundary
        if (globalPos[0] > domainSize_[0] - eps_)
        {
            coordinate = globalPos[1];
            boundaryIndex = 3;
        }

        for (unsigned int segmentCount = 0;
             segmentCount < boundaryConditions_[boundaryIndex].size();
             segmentCount++)
        {
            if ((boundaryConditions_[boundaryIndex][segmentCount].from < coordinate) &&
                    (coordinate < boundaryConditions_[boundaryIndex][segmentCount].to))
            {
                values = boundaryConditions_[boundaryIndex][segmentCount].value*FluidSystem::density(0.0,0.0)*(-1);
                return values;
            }
        }
        return values;
    }

    // \}

private:
    std::vector<BoundarySegment> boundaryConditions_[4];
    GlobalPosition domainSize_;
};

} // end namespace Dumux

#endif
