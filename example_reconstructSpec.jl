using TOFData.SynthMassSpec
using Plots

pythonplot()

M = 200
N = 5
sigma = 4.0

CreateCompoundSpectrum = compoundSpectraMatrix(N,M,sigma)
positions = CreateCompoundSpectrum[2]

TotalSpectrum = totalSpecMatrix(N,CreateCompoundSpectrum[1])



G = gaussianBasisMatrix(M,positions,sigma,N)

A = estimatePeaks(G,TotalSpectrum)
rec = reconstructSpec(G,A)

plt1 = plotSpec(TotalSpectrum, M, "TotalSpectrum")
plt2 = plotSpec(rec,M,"reconstructedSpec")

display(plot(plt1[1], plt2[1], size=(800,500)))

