# TOFData

### Description

A small package that allows users to create simple synthetic mass spectra with randomly generated peaks and peak  
positions for a number of n compounds. Users can plot the spectra and safe the data to HDF5 files and CSV files.  


### Function Documentation

- ##### SynthMassSpec module:  
    Handles creating spectra, plotting and reconstructing spectra from a gaussian basis matrix.  

    - compoundSpectraMatrix(comps::Int64, bins::Int64, sig::Float64):  
        Calculate a synthetic mass spectrum with three peaks for each of n different compounds.  

        Peaks are calculated using $$A\exp\left(-\frac{(m/z-\mu)^2}{2\sigma^2}\right)$$ where amplitude A  
        is choosen by a random number generator.  
            m/z ... mz bins or positions  
            $$\mu$$ ... position of a peak  
            $$\sigma$$ ... standard deviation  
        The function also adds a small ammount of random noise to the spectrum.  
    - totalSpecMatrix(comps::Int64, spec::Matrix{Float64}):  
        Take matrix containing seperate spectra for each compound and combine into one total spectrum.  
        Returns a 1 x bins matrix where each entry contains the Intensity value at a measurement point (mz bin).  
    - plotSpec(spec::Matrix{Float64}, bins::Int64, Title::String = "", separate=false):  
        Allow to plot mass spectra. This function creates plots for a spectrum by assigning an intensity value  
        to each mz bin. Depending on the "separate" keyword it allows to either create individual plots for each  
        compound or have them combined in one plot. Returns an array containing Plots.Plot  
        objects that can then be displayed using the Plots.jl package.  
    - gaussianBasisMatrix(bins::Int64, positions::Matrix{Float64}, sigma::Float64, comps::Int64):  
        Creates a matrix (200 x n, with n: nr of compounds) containing one Gaussian peak per column.  
        All peaks have an amplitude of one and are located at a known peak position from an already  
        created spectrum. Serves as basis for reconstructing the total spectrum.  
    - estimatePeaks(G_BasisM::Matrix{Float64}, totalSpec::Matrix{Float64}):  
        Estimates the peak amplitudes from the original spectrum.  
    - reconstructSpec(G_BasisM::Matrix{Float64}, A_est::Vector{Float64}):  
        Reconstructs the original spectrum by applying estimated amplitudes onto the gaussian basis matrix.  
- ##### storeHDF5 module:  
    Handles the creation of HDF5 files and storeing data.  

    - createHDF5(file_name::String):  
        Creates an HDF5 file with a predetermined structure containing the following groups:  
            mz_bins, total_spectrum, peak_positions, peak_intensities  
    - safeToHDF5(file_name::String, group::String, dataset_name::String, dataset::Any):  
        Allows to store data of multiple datasets for multiple different randomly generated mass spectra.  
        It is assumed that users will only store data according to the previously mentioned groups and  
        generated using this package. It is recommended to use the same name for the data of each dataset  
        within the different groups: mz_bins(dataset1, dataset2, dataset3,...); total_spectrum(dataset1,  
        dataset2, dataset3, ...) ...  
    - readHDF5(file_name::String, group::String, dataset_name::String):  
        Allows to read data from a group within an HDF5 file.  
- ##### storeCSV module:  
    Handles the storing of core result data in CSV files.  

    - h5_to_csv(h5_filename::String, csv_filename::String):  
        Creates a dataframe conaining: Dataset Name, Compound Nr., Peak Nr., Peak Position, Amplitude  
        This function relys heavily on the aforementioned file structure of the HDF5 file from which  
        data is retrived.  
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
        csv_filename should end in .csv  


### Requirements

- Julia v1.13
- Plots v1.41.9
- DataFrames v1.8.3
- HDF5 v0.17.4
- CSV v1.3.0


### Installation

##### Option one:  installing directly from GitHub using Julia Package manager
- Open the Julia REPL in your desired working envirnoment  
- Execute:  
    using Pkg  
    Pkg.add(url="https://github.com/MoritzKubi/TOFData.git")  
- Julia automaticaly installs package and its dependencies.  
- After installation, load the package using:  
    using TOFData  
- Run the tests using:  
    Pkg.test("TOFData)

##### Option two: using git clone  
- In git bash or a Terminal:  
    git clone https://github.com/MoritzKubi/TOFData.git  
- This creates a file "TOFData" in your current directory.  
- Move to repository using:  
    cd ./path/to/TOFData  
- Open Julia REPL, execute:  
    using Pkg  
    Pkg.activate(".")
    Pkg.instantiate()  
    Pkg.test()  
- Load the Package:  
    using TOFData  

### AI statement:  

Chat GPT was used as debugging tool and to get information/recommendations for unclear or unknown functions,  methodes or packages. The majority of runtests.jl was directly taken from Chat GPT after thurough inspection for  
correctnes and useability.

[![Build Status](https://github.com/Moritz Kubitschek/TOFData.jl/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/Moritz Kubitschek/TOFData.jl/actions/workflows/CI.yml?query=branch%3Amaster)
