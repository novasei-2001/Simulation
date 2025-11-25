// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 *
 * \brief The spatial params for the groundwater exercise (1p-stationary, finite volumes)
 */

#ifndef DUMUX_LECTURE_MHS_GROUNDWATER_SPATIALPARAMS_HH
#define DUMUX_LECTURE_MHS_GROUNDWATER_SPATIALPARAMS_HH

#include <dumux/common/parameters.hh>
#include <dumux/porousmediumflow/fvspatialparams1p.hh>

namespace Dumux {

/*!
 * \brief The spatial parameters class for the groundwater exercise using the
          incompressible 1p model
 */
template<class GridGeometry, class Scalar>
class GroundwaterSpatialParams
: public FVPorousMediumFlowSpatialParamsOneP<GridGeometry, Scalar,
                                             GroundwaterSpatialParams<GridGeometry, Scalar>>
{
    using GridView = typename GridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename FVElementGeometry::SubControlVolume;

    using ThisType = GroundwaterSpatialParams<GridGeometry, Scalar>;
    using ParentType = FVPorousMediumFlowSpatialParamsOneP<GridGeometry, Scalar, ThisType>;

    static constexpr int dimWorld = GridView::dimensionworld;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;

    struct Lens
    {
        Lens(const GlobalPosition& upRight, const GlobalPosition& lowLeft, const Scalar& perm)
        : upperRight(upRight), lowerLeft(lowLeft), permeability(perm) {}

        const GlobalPosition upperRight;
        const GlobalPosition lowerLeft;
        const Scalar permeability;
    };



public:
    using PermeabilityType = Scalar;
    GroundwaterSpatialParams(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    {
        extrusionFactor_ = getParam<Scalar>("Grid.Depth");

        // factor converting K_f to intrinsic permeability
        const Scalar permFactor = 0.001/(1000*9.81);

        // the background permeability
        permeability_ = getParam<Scalar>("SpatialParams.HydraulicConductivity")*permFactor;

        // Read the lenses
        auto lenses = getParam<std::vector<Scalar>>("SpatialParams.Lenses");
        unsigned int numLenses = std::trunc(lenses.size()/5); // make it robust by truncating

        for (unsigned int lensIdx = 0; lensIdx < numLenses; ++lensIdx)
        {
            const unsigned int i = 5*lensIdx;
            lenses_.push_back(Lens({lenses[i+1], lenses[i+3]},
                                   {lenses[i], lenses[i+2]},
                                   lenses[i+4]*permFactor));
        }
    }

    /*!
     * \brief Function for defining the (intrinsic) permeability \f$[m^2]\f$.
     *
     * \param globalPos The global position
     * \return The intrinsic permeability
     */
    PermeabilityType permeabilityAtPos(const GlobalPosition& globalPos) const
    {
        if(!lenses_.empty())
        {
            // check if we are in one of the lenses
            for (const auto& lens : lenses_)
                if (isInLens_(lens, globalPos))
                {
                    // the permeabilty is the lens permeability
                    return lens.permeability;
                }
        }

        // if we are not inside any lens return background permeability
        return permeability_;
    }

    /*!
     * \brief Defines the porosity \f$\mathrm{[-]}\f$.
     *
     * \param globalPos The global position
     */
    Scalar porosityAtPos(const GlobalPosition& globalPos) const
    { return 0.4; }

    /*!
     * \brief Define the temperature in the domain in Kelvin.
     * \param globalPos The global position
     */
    Scalar temperatureAtPos(const GlobalPosition& globalPos) const
    { return 283.15; }

    /*!
     * \brief Define the extrusion of the domain at a given position.
     */
    Scalar extrusionFactorAtPos(const GlobalPosition& globalPos) const
    { return extrusionFactor_; }

private:
    bool isInLens_(const Lens& lens, const GlobalPosition& globalPos) const
    {
        for (int i = 0; i < dimWorld; ++i) {
            if (globalPos[i] < lens.lowerLeft[i] + eps_ || globalPos[i] > lens.upperRight[i] - eps_)
                return false;
        }
        return true;
    }

    std::vector<Lens> lenses_;

    Scalar extrusionFactor_;
    PermeabilityType permeability_;

    static constexpr Scalar eps_ = 1e-6;
};

} // end namespace Dumux

#endif
