# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_input_file_links()

dumux_add_test(NAME fuelcell
              TIMEOUT 1800
              SOURCES fuelcell.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_SOURCE_DIR}/lecture/references/fuelcell-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/fuelcell-00010.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/fuelcell -TimeLoop.TEnd 1")
