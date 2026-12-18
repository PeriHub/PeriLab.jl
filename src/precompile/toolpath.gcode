; SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
;
; SPDX-License-Identifier: BSD-3-Clause
; two layers, for the precompile workload of --inspect
G90
M83
G1 Z0.2 F600
G1 X0 Y0 F3000
G1 X10 Y0 E0.5 F1200
G1 X10 Y10 E0.5
G1 Z0.4 F600
G1 X0 Y10 E0.5 F1200
G1 X0 Y0 E0.5
