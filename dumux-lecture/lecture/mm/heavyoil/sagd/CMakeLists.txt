# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

add_input_file_links()

dumux_add_test(NAME sagd
              SOURCES sagd.cc
              TIMEOUT 1800
              COMMAND ${CMAKE_CURRENT_BINARY_DIR}/sagd
              CMD_ARGS -TimeLoop.TEnd 43200 -TimeLoop.MaxTimeStepSize 21600)
