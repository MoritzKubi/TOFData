using TOFData.SynthMassSpec
using Plots

#set backend for Plots to resolve issue with displaying multiple plots
pythonplot()

M = 200     #nr. m/z bins
N = 5       #nr. of compounds
sigma = 4.0

CompoundSpectrum, pos = compoundSpectraMatrix(N,M,sigma)

TotalSpectrum = totalSpecMatrix(N,CompoundSpectrum)

plot1 = plotSpec(CompoundSpectrum, M, "", true)
plot2 = plotSpec(TotalSpectrum, M, "TotalSpectrum")

display.(plot1)
display(plot2[1])