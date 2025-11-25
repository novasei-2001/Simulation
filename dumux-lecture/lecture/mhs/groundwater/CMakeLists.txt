# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_input_file_links()
dune_symlink_to_source_files(FILES "contourplots.py")

dumux_add_test(NAME groundwater
              SOURCES groundwater.cc
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS --script fuzzy
                       --files ${CMAKE_SOURCE_DIR}/lecture/references/groundwater-reference.vtu
                               ${CMAKE_CURRENT_BINARY_DIR}/groundwater-00001.vtu
                       --command "${CMAKE_CURRENT_BINARY_DIR}/groundwater")
