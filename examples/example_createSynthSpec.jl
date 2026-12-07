using TOFData.SynthMassSpec
using Plots

# define initial conditions
M = 200     #nr. m/z bins
N = 5       #nr. of compounds
sigma = 4.0

# create spectra for N compounds
CompoundSpectrum = compoundSpectraMatrix(N, M, sigma)

# combine compound spectra to total spectrum
TotalSpectrum = totalSpecMatrix(N,CompoundSpectrum.spectra)

# allow for all Figures to be shown at once
default(reuse=false)

# create plots
plt = plotSpec(CompoundSpectrum.spectra, M, "", true)

# if only one plot is created, it still has to be accessed directly using [1]
plt2 = plotSpec(TotalSpectrum, M, "total spectrum")[1]
plt3 = plotSpec(CompoundSpectrum.spectra, M, "combined spectra", false)[1]

plt_final = plot(plt[1], plt[2], plt[3], plt[4], plt[5], plt2, plt3, layout=(4,2), size=(1200,1400))


# show plots
display(plt_final)