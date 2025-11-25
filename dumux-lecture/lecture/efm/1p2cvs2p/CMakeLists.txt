# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_input_file_links()

dumux_add_test(NAME lens1p2cexercise1
              TIMEOUT 1800
              SOURCES lens1p2cexercise1.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_SOURCE_DIR}/lecture/references/lens-1p2c-exercise1-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/lens-1p2c-00103.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/lens1p2cexercise1 ${CMAKE_CURRENT_SOURCE_DIR}/exercise1.input -Problem.Name lens-1p2c"
                       --zeroThreshold {"x^N2_liq":1e-18,"X^N2_liq":1e-18})

dumux_add_test(NAME lens2pexercise1
              TIMEOUT 1800
              SOURCES lens2pexercise1.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_SOURCE_DIR}/lecture/references/lens-2p-exercise1-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/lens-2p-00101.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/lens2pexercise1 ${CMAKE_CURRENT_SOURCE_DIR}/exercise1.input -Problem.Name lens-2p")
