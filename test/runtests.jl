using TOFData.SynthMassSpec, TOFData.storeHDF5, TOFData.storeCSV
using Test
using HDF5, CSV, DataFrames

@testset "test SynthMassSpec" begin

    @testset "test compoundSpectraMatrix" begin

        @testset "test compoundSpectraMatrix return structure and types" begin
            result = compoundSpectraMatrix(5,200,4.0)

            # test if return holds expected propertys
            @test hasproperty(result, :spectra)
            @test hasproperty(result, :peak_pos)
            @test hasproperty(result, :mz_bins)
            @test hasproperty(result, :amplitudes)

            # test types of returns
            @test result.spectra isa Matrix{Float64}
            @test result.peak_pos isa Matrix{Float64}
            @test result.mz_bins isa Vector{Float64}
            @test result.amplitudes isa Matrix{Float64}
        end

        @testset "test compoundSpectraMatrix return dimensions" begin
            comps = 5
            bins = 200
            sig = 4.0

            result = compoundSpectraMatrix(comps,bins,sig)

            @test size(result.spectra) == (comps,bins)
            @test size(result.peak_pos) == (comps,3)
            @test length(result.mz_bins) == bins
            @test size(result.amplitudes) == (comps,3)
        end

        @testset "test compoundSpectraMatrix values of returns" begin
            comps = 5
            bins = 200
            sig = 4.0

            result = compoundSpectraMatrix(comps,bins,sig)

            # test if returns actually hold nonzero values
            @test result.spectra != zeros(comps,bins)
            @test result.peak_pos != zeros(comps,3)
            @test result.mz_bins == collect(1.0:bins)
            @test result.amplitudes != zeros(comps,3)
        end

        @testset "test compoundSpectraMatrix properties of returns" begin
            comps = 5
            bins = 200
            sig = 4.0

            result = compoundSpectraMatrix(comps,bins,sig)

            # test if peak positions are in range of bins
            @test all(1 .<= result.peak_pos .<= bins)

            # test range of amplitudes
            @test all(50.0 .<= result.amplitudes .<= 180.0)

            # test for finite values
            @test all(isfinite, result.spectra)
            @test all(isfinite, result.peak_pos)
            @test all(isfinite, result.mz_bins)
            @test all(isfinite, result.amplitudes)
        end

    end

    @testset "totalSpecMatrix" begin
        
        @testset "test totalSpecMatrix output dimensions and data type" begin
            comps = 5
            bins = 100
            spec = rand(comps,bins)

            result = totalSpecMatrix(comps,spec)

            # test dimensions
            @test size(result) == (1,bins)

            # test type
            @test result isa Matrix{Float64}
        end

        @testset "test matrix multiplication" begin
            spec = [
                1.0 2.0 3.0;
                4.0 5.0 6.0;
                7.0 8.0 9.0
            ]

            result = totalSpecMatrix(3,spec)
            expected = [12.0 15.0 18.0]

            @test result == expected
        end
    end

    @testset "plotSpec" begin
        @testset "correct number of plots" begin
            spec = rand(5, 100)

            # Individual plots
            result = plotSpec(spec, 100, "", true)
            @test length(result) == 5

            # Combined plot
            result = plotSpec(spec, 100, "", false)
            @test length(result) == 1
        end

        @testset "correct plot dimensions and type" begin
            
        end

        @testset "behaviour of separate = true/false" begin
            spec = rand(5, 100)

            # Separate plots
            result = plotSpec(spec, 100, "", true)

            for p in result
                @test length(p.series_list) == 1
            end

            # Combined plot
            result = plotSpec(spec, 100, "", false)

            @test length(result[1].series_list) == 5

        end

        @testset "default separate keyword" begin
            spec = rand(5, 100)

            result = plotSpec(spec, 100)

            @test length(result) == 1
            @test length(result[1].series_list) == 5
        end
    end

    @testset "gaussianBasisMatrix" begin

        @testset "gutput dimensions" begin
            bins = 100
            comps = 3
            positions = [20.0 40.0;
                        30.0 60.0;
                        50.0 80.0]
            sigma = 2.0

            result = gaussianBasisMatrix(bins, positions, sigma, comps)

            @test size(result) == (bins, comps)
            @test result isa Matrix{Float64}
        end

        @testset "gaussian properties" begin
            bins = 100
            comps = 2
            positions = [50.0 70.0;
                        30.0 60.0]
            sigma = 3.0

            result = gaussianBasisMatrix(bins, positions, sigma, comps)

            @test all(isfinite, result)
            @test all(result .>= 0)
        end

        @testset "peak positions" begin
            bins = 100
            comps = 1
            positions = reshape([50.0], 1, 1)
            sigma = 2.0

            result = gaussianBasisMatrix(bins, positions, sigma, comps)

            @test result[50, 1] ≈ 1.0
            @test argmax(result[:, 1]) == 50
        end

        @testset "multiple gaussian peaks" begin
            bins = 100
            comps = 1
            positions = [30.0 50.0 70.0]
            sigma = 2.0

            result = gaussianBasisMatrix(bins, positions, sigma, comps)

            x = collect(1:bins)

            expected = zeros(bins)

            for pos in positions
                expected .+= exp.(-((x .- pos).^2) ./ (2*sigma^2))
            end

            @test result[:, 1] ≈ expected
        end

        @testset "different sigma" begin
            bins = 100
            comps = 1
            positions = reshape([50.0], 1, 1)

            narrow = gaussianBasisMatrix(bins, positions, 1.0, comps)
            broad = gaussianBasisMatrix(bins, positions, 5.0, comps)

            @test narrow[50, 1] ≈ 1.0
            @test broad[50, 1] ≈ 1.0

            @test narrow[52, 1] < broad[52, 1]
        end
    end

    @testset "estimatePeaks" begin
        
    end

    @testset "reconstructSpec" begin
        
    end
end

@testset "test storeHDF5" begin

    groups = ["mz_bins", "total_spectrum", "peak_positions", "peak_intensities"]

    @testset "createHDF5" begin

        @testset "HDF5 file creation" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                @test isfile(filename)
                @test filesize(filename) > 0
            end
        end

        @testset "HDF5 group creation" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                h5open(filename, "r") do file
                    @test haskey(file, "mz_bins")
                    @test haskey(file, "total_spectrum")
                    @test haskey(file, "peak_positions")
                    @test haskey(file, "peak_intensities")
                end
            end
        end

        @testset "Empty HDF5 groups" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                h5open(filename, "r") do file
                    for group in groups
                        @test isempty(keys(file[group]))
                    end
                end
            end
        end
    end

    @testset "safeToHDF5" begin
        
        @testset "dataset creation" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                dataset = collect(1.0:100.0)

                safeToHDF5(filename, "mz_bins", "bins", dataset)

                h5open(filename, "r") do file
                    @test haskey(file["mz_bins"], "bins")
                end
            end
        end

        @testset "dataset integrity" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                dataset = collect(1.0:100.0)

                safeToHDF5(filename, "mz_bins", "bins", dataset)

                h5open(filename, "r") do file
                    loaded_data = read(file["mz_bins"]["bins"])

                    @test loaded_data == dataset
                end
            end
        end

        @testset "different dataset types" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                vector_data = collect(1.0:100.0)
                matrix_data = rand(5, 3)

                safeToHDF5(filename, "mz_bins", "bins", vector_data)
                safeToHDF5(filename, "peak_positions", "positions", matrix_data)

                h5open(filename, "r") do file
                    @test read(file["mz_bins"]["bins"]) == vector_data
                    @test read(file["peak_positions"]["positions"]) == matrix_data
                end
            end
        end

        @testset "Multiple datasets" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                data1 = [1.0, 2.0, 3.0]
                data2 = [4.0, 5.0, 6.0]

                safeToHDF5(filename, "mz_bins", "bins1", data1)
                safeToHDF5(filename, "mz_bins", "bins2", data2)

                h5open(filename, "r") do file
                    @test haskey(file["mz_bins"], "bins1")
                    @test haskey(file["mz_bins"], "bins2")

                    @test read(file["mz_bins"]["bins1"]) == data1
                    @test read(file["mz_bins"]["bins2"]) == data2
                end
            end
        end

        @testset "Writing to different groups" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                safeToHDF5(filename, "mz_bins", "bins", [1.0, 2.0])
                safeToHDF5(filename, "total_spectrum", "total", rand(1, 10))
                safeToHDF5(filename, "peak_positions", "positions", rand(3, 3))
                safeToHDF5(filename, "peak_intensities", "intensities", rand(3, 3))

                h5open(filename, "r") do file
                    @test haskey(file["mz_bins"], "bins")
                    @test haskey(file["total_spectrum"], "total")
                    @test haskey(file["peak_positions"], "positions")
                    @test haskey(file["peak_intensities"], "intensities")
                end
            end
        end

        @testset "invalid group" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                @test_throws Exception safeToHDF5(
                    filename, "wrong_group", "data", [1.0, 2.0]
                )
            end
        end
    end

    @testset "readHDF5" begin
        
        @testset "data retrieval" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                dataset = [1.0, 2.0, 3.0, 4.0]

                safeToHDF5(filename, "mz_bins", "bins", dataset)

                result = readHDF5(filename, "mz_bins", "bins")

                @test result == dataset
            end
        end

        @testset "different dataset types" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                vector_data = collect(1.0:100.0)
                matrix_data = rand(5, 3)

                safeToHDF5(filename, "mz_bins", "bins", vector_data)
                safeToHDF5(filename, "peak_positions", "positions", matrix_data)

                loaded_vector = readHDF5(filename, "mz_bins", "bins")
                loaded_matrix = readHDF5(filename, "peak_positions", "positions")

                @test loaded_vector isa Vector{Float64}
                @test loaded_matrix isa Matrix{Float64}

                @test loaded_vector == vector_data
                @test loaded_matrix == matrix_data
            end
        end

        @testset "reading from different groups" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                data = rand(3, 3)

                safeToHDF5(filename, "mz_bins", "bins", collect(1.0:10.0))
                safeToHDF5(filename, "total_spectrum", "total", data)
                safeToHDF5(filename, "peak_positions", "positions", data)
                safeToHDF5(filename, "peak_intensities", "intensities", data)

                @test readHDF5(filename, "mz_bins", "bins") == collect(1.0:10.0)
                @test readHDF5(filename, "total_spectrum", "total") == data
                @test readHDF5(filename, "peak_positions", "positions") == data
                @test readHDF5(filename, "peak_intensities", "intensities") == data
            end
        end

        @testset "multiple datasets" begin
            mktempdir() do dir
                filename = joinpath(dir, "test.h5")

                createHDF5(filename)

                data1 = [1.0, 2.0, 3.0]
                data2 = [4.0, 5.0, 6.0]

                safeToHDF5(filename, "mz_bins", "bins1", data1)
                safeToHDF5(filename, "mz_bins", "bins2", data2)

                result1 = readHDF5(filename, "mz_bins", "bins1")
                result2 = readHDF5(filename, "mz_bins", "bins2")

                @test result1 == data1
                @test result2 == data2
            end
        end
    end
end

@testset "test storeCSV" begin

    @testset "h5_to_csv" begin
        
        # controlled test data
        peak_pos = [
            20.0 40.0 60.0;
            30.0 50.0 70.0]

        amplitudes = [
            100.0 120.0 150.0;
            80.0  90.0 110.0]

        @testset "CSV file creation" begin
            mktempdir() do dir
                h5_filename = joinpath(dir, "test.h5")
                csv_filename = joinpath(dir, "test.csv")

                createHDF5(h5_filename)

                safeToHDF5(h5_filename, "peak_positions", "dataset1", peak_pos)
                safeToHDF5(h5_filename, "peak_intensities", "dataset1", amplitudes)

                h5_to_csv(h5_filename, csv_filename)

                @test isfile(csv_filename)
                @test filesize(csv_filename) > 0
            end
        end

        @testset "DataFrame structure" begin
            mktempdir() do dir
                h5_filename = joinpath(dir, "test.h5")
                csv_filename = joinpath(dir, "test.csv")

                createHDF5(h5_filename)

                safeToHDF5(h5_filename, "peak_positions", "dataset1", peak_pos)
                safeToHDF5(h5_filename, "peak_intensities", "dataset1", amplitudes)

                h5_to_csv(h5_filename, csv_filename)

                df = CSV.read(csv_filename, DataFrame, comment="#")

                @test df isa DataFrame
                @test nrow(df) == 6

                @test names(df) == [
                    "Dataset", "Compound", "Peak",
                    "Position", "Amplitude"
                ]
            end
        end

        @testset "data integrity" begin
            mktempdir() do dir
                h5_filename = joinpath(dir, "test.h5")
                csv_filename = joinpath(dir, "test.csv")

                createHDF5(h5_filename)

                safeToHDF5(h5_filename, "peak_positions", "dataset1", peak_pos)
                safeToHDF5(h5_filename, "peak_intensities", "dataset1", amplitudes)

                h5_to_csv(h5_filename, csv_filename)

                df = CSV.read(csv_filename, DataFrame, comment="#")

                @test df.Position == [20.0, 40.0, 60.0, 30.0, 50.0, 70.0]

                @test df.Amplitude == [100.0, 120.0, 150.0,
                                    80.0, 90.0, 110.0]
            end
        end

        @testset "compound and peak indexing" begin
            mktempdir() do dir
                h5_filename = joinpath(dir, "test.h5")
                csv_filename = joinpath(dir, "test.csv")

                createHDF5(h5_filename)

                safeToHDF5(h5_filename, "peak_positions", "dataset1", peak_pos)
                safeToHDF5(h5_filename, "peak_intensities", "dataset1", amplitudes)

                h5_to_csv(h5_filename, csv_filename)

                df = CSV.read(csv_filename, DataFrame, comment="#")

                @test df.Compound == [1, 1, 1, 2, 2, 2]
                @test df.Peak == [1, 2, 3, 1, 2, 3]
                @test all(df.Dataset .== "dataset1")
            end
        end

        @testset "Multiple datasets" begin
            mktempdir() do dir
                h5_filename = joinpath(dir, "test.h5")
                csv_filename = joinpath(dir, "test.csv")

                createHDF5(h5_filename)

                pos1 = [10.0 20.0;
                        30.0 40.0]

                amp1 = [100.0 200.0;
                        300.0 400.0]

                pos2 = [50.0 60.0;
                        70.0 80.0]

                amp2 = [500.0 600.0;
                        700.0 800.0]

                safeToHDF5(h5_filename, "peak_positions", "dataset1", pos1)
                safeToHDF5(h5_filename, "peak_intensities", "dataset1", amp1)

                safeToHDF5(h5_filename, "peak_positions", "dataset2", pos2)
                safeToHDF5(h5_filename, "peak_intensities", "dataset2", amp2)

                h5_to_csv(h5_filename, csv_filename)

                df = CSV.read(csv_filename, DataFrame, comment="#")

                @test nrow(df) == 8

                @test count(df.Dataset .== "dataset1") == 4
                @test count(df.Dataset .== "dataset2") == 4

                @test df.Position == [10.0, 20.0, 30.0, 40.0,
                                    50.0, 60.0, 70.0, 80.0]

                @test df.Amplitude == [100.0, 200.0, 300.0, 400.0,
                                    500.0, 600.0, 700.0, 800.0]
            end
        end

        @testset "mismatching dataset names" begin
            mktempdir() do dir
                h5_filename = joinpath(dir, "test.h5")
                csv_filename = joinpath(dir, "test.csv")

                createHDF5(h5_filename)

                safeToHDF5(h5_filename, "peak_positions", "dataset1", rand(2, 3))
                safeToHDF5(h5_filename, "peak_intensities", "dataset2", rand(2, 3))

                @test_throws ErrorException h5_to_csv(
                    h5_filename, csv_filename
                )
            end
        end

        @testset "Mismatching matrix dimensions" begin
            mktempdir() do dir
                h5_filename = joinpath(dir, "test.h5")
                csv_filename = joinpath(dir, "test.csv")

                createHDF5(h5_filename)

                pos = rand(2, 3)
                amp = rand(2, 4)

                safeToHDF5(h5_filename, "peak_positions", "dataset1", pos)
                safeToHDF5(h5_filename, "peak_intensities", "dataset1", amp)

                @test_throws ErrorException h5_to_csv(
                    h5_filename, csv_filename
                )
            end
        end
    end
end
