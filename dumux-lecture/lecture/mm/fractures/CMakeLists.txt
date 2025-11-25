# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

dune_symlink_to_source_files(FILES "grids" "fracture_exercise.input" "plot.p")

# test for the exercise
dumux_add_test(NAME fracture_exercise
              TIMEOUT 1800
              CMAKE_GUARD "( dune-foamgrid_FOUND AND dune-alugrid_FOUND )"
              SOURCES fractures.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                 --files ${CMAKE_SOURCE_DIR}/lecture/references/fractures-matrix-reference.vtu
                         ${CMAKE_CURRENT_BINARY_DIR}/matrix-00018.vtu
                         ${CMAKE_SOURCE_DIR}/lecture/references/fractures-fractures-reference.vtp
                         ${CMAKE_CURRENT_BINARY_DIR}/fractures-00018.vtp
                 --command "${CMAKE_CURRENT_BINARY_DIR}/fracture_exercise -TimeLoop.TEnd 50")
