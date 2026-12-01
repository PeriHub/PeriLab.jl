# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Runs every example of examples/examples.yaml at its CI level (reference, full, dry or parse, see
# the comments there). Folders marked `tested` are covered by test/fullscale_tests.

is_result(file) = occursin(r"\.e(\.\d+)*$|\.csv$", file)

for (name, entry) in PeriLab.example_manifest()
    get(entry, "tested", false) && continue
    dir = PeriLab.example_dir(name, entry)
    broken = get(entry, "broken", Dict())
    @testset "$name" begin
        cd(dir) do
            haskey(entry, "prepare") &&
                Base.include(Module(), joinpath(dir, entry["prepare"]))
            for (deck, level) in entry["decks"]
                level == "parse" && continue
                @testset "$deck" begin
                    before = Set(readdir())
                    code = try
                        PeriLab.run(deck; silent = true, dry_run = level == "dry")
                    catch e
                        @error "$name/$deck" exception = (e, catch_backtrace())
                        -1
                    end
                    if haskey(broken, deck)
                        @test_broken code == 0
                    else
                        @test code == 0
                    end
                    stem = splitext(deck)[1]
                    if level == "reference" && code == 0
                        compare_results(stem, "compare", 1)
                    end
                    # results of runs that passed are removed, failed ones stay for the CI
                    # artifact; compare_results removes the compared result only if it matches
                    if code == 0 || haskey(broken, deck)
                        compared = level == "reference" ? stem * ".e" : ""
                        foreach(f -> rm(f; force = true),
                                filter(f -> is_result(f) && f != compared,
                                       setdiff(readdir(), before)))
                    end
                end
            end
        end
    end
end
