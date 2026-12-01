# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

folder_name = basename(@__FILE__)[1:(end - 3)]
# the MPI runs are in test_MPI_batch.jl
cd("fullscale_tests/" * folder_name) do
    redirect_stdio(stdout = devnull, stderr = devnull) do # the non-silent path, quietly
        PeriLab.run("test_bond_based_elastic_2D.yaml"; silent = false)
    end
    compare_results("test_bond_based_elastic_2D", folder_name, 1)
    run_perilab("test_static_bond_based_elastic_2D", 1, true, folder_name)
    run_perilab("test_bond_based_elastic_3D", 1, true, folder_name)
    run_perilab("test_unified_bond_based_elastic_2D", 1, true, folder_name)
    run_perilab("test_unified_bond_based_elastic_3D", 1, true, folder_name)
end
