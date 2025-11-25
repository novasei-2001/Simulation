# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_input_file_links()

# for the test only simulate one week
dumux_add_test(NAME naplinfiltration3p
              TIMEOUT 1800
              SOURCES naplinfiltration3p.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_SOURCE_DIR}/lecture/references/naplinfiltration3p-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/naplinfiltration3p-00003.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/naplinfiltration3p -TimeLoop.TEnd 604800 -TimeLoop.EpisodeLength 302400 -Output.PlotFluidMatrixInteractions false")
