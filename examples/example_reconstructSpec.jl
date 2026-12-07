using TOFData.SynthMassSpec
using Plots

# define initial conditions
M = 200         #nr. m/z bins
N = 5           #nr. of compounds
sigma = 4.0     

# create compound spectra
CompoundSpectrum = compoundSpectraMatrix(N,M,sigma)

# combine into total spectrum
TotalSpectrum = totalSpecMatrix(N,CompoundSpectrum.spectra)

default(reuse=false)

# calculate gaussian basis matrix and estimated peaks
G = gaussianBasisMatrix(M,CompoundSpectrum.peak_pos,sigma,N)
A = estimatePeaks(G,TotalSpectrum)

# create reconstructed spectrum
rec = reconstructSpec(G,A)

# plot both spectra to compare
plt1 = plotSpec(TotalSpectrum, M, "TotalSpectrum")
plt2 = plotSpec(rec,M,"reconstructedSpec")
display(plot(plt1[1], plt2[1], size=(800,500)))

