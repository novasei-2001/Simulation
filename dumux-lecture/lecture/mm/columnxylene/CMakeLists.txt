# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_input_file_links()
dune_symlink_to_source_files(FILES grids)

dumux_add_test(NAME columnxyleneexercise
              SOURCES columnxyleneexercise.cc
              COMPILE_DEFINITIONS TYPETAG=ColumnProblemBoxTypeTag
              TIMEOUT 1200
              COMMAND ${DUMUX_RUNTEST}
              CMD_ARGS  --script fuzzy
                        --files ${CMAKE_SOURCE_DIR}/lecture/references/columnxylol-reference.vtu
                                ${CMAKE_CURRENT_BINARY_DIR}/columnxylol-00006.vtu
                        --command "${CMAKE_CURRENT_BINARY_DIR}/columnxyleneexercise -Grid.File ${CMAKE_CURRENT_SOURCE_DIR}/grids/column.dgf -TimeLoop.EpisodeLength 100 -TimeLoop.TEnd 600")
