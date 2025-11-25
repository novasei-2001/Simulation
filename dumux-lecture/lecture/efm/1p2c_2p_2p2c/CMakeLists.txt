# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_input_file_links()

dumux_add_test(NAME lens2pexercise3
              TIMEOUT 1800
              SOURCES lens2pexercise3.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_SOURCE_DIR}/lecture/references/lens-2p-exercise3-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/lens-2p-00011.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/lens2pexercise3 -ParameterFile ${CMAKE_CURRENT_SOURCE_DIR}/exercise3.input -Problem.Name lens-2p")

dumux_add_test(NAME lens2p2cexercise3
              TIMEOUT 1800
              SOURCES lens2p2cexercise3.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_SOURCE_DIR}/lecture/references/lens-2p2c-exercise3-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/lens-2p2c-00011.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/lens2p2cexercise3 -ParameterFile ${CMAKE_CURRENT_SOURCE_DIR}/exercise3.input -Problem.Name lens-2p2c -SpatialParams.Temperature 313.15")

dumux_add_test(NAME lens1p2cexercise3
              TIMEOUT 1800
              SOURCES lens1p2cexercise3.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_SOURCE_DIR}/lecture/references/lens-1p2c-exercise3-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/lens-1p2c-00011.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/lens1p2cexercise3 -ParameterFile ${CMAKE_CURRENT_SOURCE_DIR}/exercise3.input -Problem.Name lens-1p2c")
