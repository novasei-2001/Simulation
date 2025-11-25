#!/usr/bin/gnuplot -persist
# SPDX-FileCopyrightText: Copyright © DuMux-Lecture contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

#set terminal x11

set terminal pdf
set output 'escapedGas.pdf'

#Auslesen, ob gemalt werden soll (x=0 -> false) oder nicht (x=1 -> true)
# x ? quit : ( plot ... drunter)

plot "escapedGas.dat"

#first is red, second is green, third is blue
