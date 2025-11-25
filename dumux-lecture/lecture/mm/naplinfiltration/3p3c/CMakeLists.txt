# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_input_file_links()

# for the test only simulate one week
dumux_add_test(NAME naplinfiltration3p3c
              TIMEOUT 1800
              SOURCES naplinfiltration3p3c.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                 --files ${CMAKE_SOURCE_DIR}/lecture/references/naplinfiltration3p3c-reference.vtu
                         ${CMAKE_CURRENT_BINARY_DIR}/naplinfiltration3p3c-00003.vtu
                 --zeroThreshold {"Sn":5e-7,"x^mesitylene_g":1e-8,"x^mesitylene_n":1e-5,"x^mesitylene_w":5e-11}
                 --command "${CMAKE_CURRENT_BINARY_DIR}/naplinfiltration3p3c -TimeLoop.TEnd 604800 -TimeLoop.EpisodeLength 302400")
