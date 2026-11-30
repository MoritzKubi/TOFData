using TOFData.SynthMassSpec
using Plots

#set pythonplot() as backend for Plots to avoid issues displaying multiple plots
pythonplot()

M = 200         #nr. m/z bins
N = 5           #nr. of compounds
sigma = 4.0     

CompoundSpectrum, positions = compoundSpectraMatrix(N,M,sigma)

TotalSpectrum = totalSpecMatrix(N,CompoundSpectrum)

G = gaussianBasisMatrix(M,positions,sigma,N)

A = estimatePeaks(G,TotalSpectrum)
rec = reconstructSpec(G,A)

plt1 = plotSpec(TotalSpectrum, M, "TotalSpectrum")
plt2 = plotSpec(rec,M,"reconstructedSpec")
display(plot(plt1[1], plt2[1], size=(800,500)))

