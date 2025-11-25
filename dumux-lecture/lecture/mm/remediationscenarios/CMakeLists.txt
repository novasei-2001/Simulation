# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_input_file_links(remediationscenariosexercise.input)

dumux_add_test(NAME remediationscenariosexercise
              TIMEOUT 1800
              SOURCES remediationscenariosexercise.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS  --script fuzzy
                        --files ${CMAKE_SOURCE_DIR}/lecture/references/remediation-steam-reference.vtu
                             ${CMAKE_CURRENT_BINARY_DIR}/remediation-steam-00018.vtu
                        --command "${CMAKE_CURRENT_BINARY_DIR}/remediationscenariosexercise -TimeLoop.DtInitial 40 -TimeLoop.TEnd 2000 -TimeLoop.MaxTimeStepSize 50")
