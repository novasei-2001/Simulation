# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_input_file_links()

dumux_add_test(COMPILE_ONLY # the test produces different results due to the fingers on different machines
              NAME convmixexercise
              SOURCES convmixexercise.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS  --script fuzzy
                        --files ${CMAKE_SOURCE_DIR}/lecture/references/convmix-reference.vtu
                                 ${CMAKE_CURRENT_BINARY_DIR}/convmix-00021.vtu
                        --command "${CMAKE_CURRENT_BINARY_DIR}/convmixexercise -TimeLoop.TEnd 1.9e8")
