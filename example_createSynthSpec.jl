using TOFData.SynthMassSpec
using Plots

pythonplot()

M = 200
N = 5
sigma = 4.0

CompoundSpectrum = compoundSpectraMatrix(N,M,sigma)

TotalSpectrum = totalSpecMatrix(N,CompoundSpectrum)

plot1 = plotSpec(CompoundSpectrum, M, "", true)
plot2 = plotSpec(TotalSpectrum, M, "TotalSpectrum")

display.(plot1)
display(plot2[1])