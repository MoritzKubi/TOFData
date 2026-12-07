using  TOFData.SynthMassSpec
using  TOFData.storeHDF5, TOFData.storeCSV

# define initial conditions
M = 200     #nr. m/z bins
N = 5       #nr. of compounds
sigma = 4.0


# create synthetic spectrum for N compounds
CompoundSpectrum = compoundSpectraMatrix(N, M, sigma)

# safe synthetic spectrum data
original_data = [CompoundSpectrum.mz_bins, CompoundSpectrum.spectra, CompoundSpectrum.peak_pos, CompoundSpectrum.amplitudes]

# safe synthetic data to HDF5
file_name = "first_safe_example"
groups = ["mz_bins", "total_spectrum", "peak_positions", "peak_intensities"]
datasetName = "dataset 1"
createHDF5(file_name)

for i in eachindex(groups)
    safeToHDF5(file_name, groups[i], datasetName, original_data[i])
end

# read from file, check if it matches original data
outputs = []
for j in eachindex(groups)
    if readHDF5(file_name, groups[j], datasetName) == original_data[j]
        push!(outputs, "$(groups[j]): correct")
    else
        push!(outputs, "$(groups[j]): not correct")
    end
end

# print results of test
for i in eachindex(outputs)
    println(outputs[i])
end


# write core data to CSV file
h5_to_csv(file_name, "first_csv_example.csv")