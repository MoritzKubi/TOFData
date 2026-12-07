module storeHDF5

    using HDF5
    export createHDF5, safeToHDF5, readHDF5

    groups = ["mz_bins", "total_spectrum", "peak_positions", "peak_intensities"]


    """
        createHDF5(filname::String)

    Create an empty HDF5 file structure to store synthetic spectrum data.

    HDF5 file is opened in create/write, containing nescecarry groups.

    #Arguments
    - file_name::String
    """
    function createHDF5(file_name::String)
        # open hdf5 file with given filname
        TOFfile = h5open(file_name, "cw")

        # create file structure
        for i in groups
            create_group(TOFfile, i)
        end

        close(TOFfile)
    end
    
    """
        safeToHDF5(file::HDF5.File, group::String, dataset_name::String, dataset::Any)

    Safe synthetic TOF data to already existing group in HDF5 file.

    Groups: mz_bins, total_spectrum, peak_positions, peak_intensities

    #Arguments
    - dataset_name::String
    - group::String
    - file::HDF5.File
    - dataset::Any
    """
    function safeToHDF5(file_name::String, group::String, dataset_name::String, dataset::Any)
        # open hdf5 file 
        file = h5open(file_name, "r+")

        # safe given data to group; show error if one occures
        try
            file[group][dataset_name] = dataset
        catch error
            println("ERROR: ", error)
            rethrow()
        end
        
        close(file)
    end

    """
        readHDF5(file_name::String, group::String, dataset_name::String)

    Read dataset from specified group in HDF5 file.

    #Arguments
    -file_name::String
    -group::String
    -dataset_name::String

    #Returns
    -rd::Any    Data retrived from given group and dataset
    """
    function readHDF5(file_name::String, group::String, dataset_name::String)
        # open file
        file = h5open(file_name, "r")

        # read data 
        rd = read(file[group][dataset_name])

        close(file)

        return rd
    end
end


module storeCSV

    using DataFrames, CSV, HDF5
    export h5_to_csv

    """
        h5_to_csv(h5_filename::String, csv_filename::String)
    
    create datafreame based on data from HDF5 file that stores synthetic spectrum core data (peak positions, peak amplitudes)

    HDF5 file has to have been created with or have the same structure as in: storeHDF5 module. Dataset names
    in different groups must be the same for the same dataset (see below).
    groups: ["mz_bins", "total_spectrum", "peak_positions", "peak_intensities"]

    Example file structure:
        myfile.h5
            │
            ├── peak_positions
            │   ├── dataset1  (5x3 Matrix)
            │   ├── dataset2  (5x3 Matrix)
            │   └── ...
            │
            ├── peak_intensities
            │   ├── dataset1  (5x3 Matrix)
            │   ├── dataset2  (5x3 Matrix)
            │   └── ...
            │
            ├── mz_bins
            └── total_spectrum

    #Arguments
    -h5_filename::String
    -csv_filename::String   recommended: end with ".csv"
    """
    function h5_to_csv(h5_filename::String, csv_filename::String)
        # open hdf5 file
        h5 = h5open(h5_filename, "r")

        # access relevant groups
        pos_grp = h5["peak_positions"]
        amp_grp = h5["peak_intensities"]

        # create vectors with all dataset names in groups
        pos_dataset_names = sort(collect(keys(pos_grp)))
        amp_dataset_names = sort(collect(keys(amp_grp)))

        # check if all pos/amp pairs exist
        if pos_dataset_names != amp_dataset_names
            error("ERROR: datasets in groups do not match!")
        end

        # set up datafreame
        df = DataFrame(Dataset = String[],
                        Compound = Int64[],
                        Peak = Int64[],
                        Position = Float64[],
                        Amplitude = Float64[]
                        )


        # extract data from hdf5, write into dataframe
        for dsName in pos_dataset_names

            # read content of each dataset in groups: 
            # Matrix where each row is one compound spectrum and each collumn one peak
            pos = read(pos_grp[dsName])
            amp = read(amp_grp[dsName])

            if size(pos) != size(amp)
                error("ERROR: Matrix dimensions do not match!")
            end

            # get dimension of matrix
            n_comps, n_peaks = size(pos)

            # write data into dataframe
            for comp in 1:n_comps
                for peak in 1:n_peaks

                    push!(df, (
                        String(dsName),
                        comp,
                        peak,
                        pos[comp, peak],
                        amp[comp, peak]
                    ))
                end
            end
        end

        
        open(csv_filename, "w") do io
            # write comment line
            println(io, "# Peak positions and corresponding amplitudes for each compound")
            CSV.write(io, df)
        
            # write dataframe into CSV file
            CSV.write(csv_filename, df, writeheader=true)
        end

        close(h5)
    end
end