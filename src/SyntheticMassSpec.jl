module SynthMassSpec

    using Random, Plots
    export compoundSpectraMatrix, totalSpecMatrix, plotSpec, gaussianBasisMatrix, estimatePeaks, reconstructSpec

    Random.seed!(42)



    """
        compoundSpectraMatrix(comps::Int64, bins::Int64, sig::Float64)

    Create Matrix containing seperate spectra of each compound (dim(m/z bins x nr compounds)).

    Peaks calculated as gaussian peaks.

    #Arguments
    -comps::Int64
    -bins::Int64
    -sig::Float64

    #Returns
    -spectra::Matrix{Float64}
    -positions::Matrix{Float64}
    """
    function compoundSpectraMatrix(comps::Int64, bins::Int64, sig::Float64)

        spectra = zeros(comps, bins)
        xz_bins = collect(1.0:bins)
        positions = zeros(comps, 3)

        for i in 1:comps
            for j in 1:3

                pos = rand(1:bins)
                amp = rand(50.0:180.0)

                peak = amp .* exp.(.-((xz_bins .- pos).^2)./(2*sig^2))

                spectra[i,:] = peak
                positions[i,j] = pos
            end
        end

        spectra .*= abs.(0.5 .* randn(comps, bins))

        return spectra, positions
    end

    """
        totalSpecMatrix(comps::Int64, spec::Matrix{Float64})

    Combine spectra of all individual compounds into total spectrum.

    #Arguments
    -comps::Int64
    -spec::Matrix{Float64}

    #Returns
    -totalSpec::Matrix{Float64}
    """
    function totalSpecMatrix(comps::Int64, spec::Matrix{Float64})
        A = ones(1,comps)
        totalSpec = A*spec

        return totalSpec
    end

    """
        plotSpec(spec::Matrix{Float64}, bins::Int64, Title::String = "", separate=false)

    Set up plots for different spectra.

    Allow different methodes according to separate keyword: either seperate plots for each compound spectrum, one
    plot combining all spectra.

    #Arguments
    -spec::Matrix{Float64}
    -bins::Int64
    -Title::String  initialy set to empty String, allows to choose title for combined spectrum
    -separate::Bool true...individual plots for each compound spectrum, false...one combined plot

    #Returns
    -plots::Vector{Plots.Plot{Plots.PythonPlotBackend}}
    """
    function plotSpec(spec::Matrix{Float64}, bins::Int64, Title::String = "", separate=false)

        mz_bins = collect(1.0:bins)
        labels = ["Compound $i" for i in 1:size(spec, 1)]

        plots = []

        if separate == true
            for i in 1:size(spec)[1]
                p = plot(mz_bins, vec(spec[i,:]),xlabel="m/z",ylabel="intensity",title="compound $i", reuse=false)
                push!(plots, p)
            end

        elseif separate == false
            p = plot(title=Title,xlabel="m/z",ylabel="intensity")
            for i in 1:size(spec)[1]
                plot!(p, mz_bins, vec(spec[i,:]))   
            end
            push!(plots, p)
        end
        
        return plots
    end

    """
        gaussianBasisMatrix(bins::Int64, positions::Matrix{Float64}, sigma::Float64, comps::Int64)

    Generate gaussian basis matrix.

    Assume that peak positions of initial spectrum are known.

    #Arguments
    -bins::Int64
    -positions::Matrix{Float64}
    -sigma::Float64
    -comps::Int64

    #Returns
    -BasisMatrix::Matrix{Float64}
    """
    function gaussianBasisMatrix(bins::Int64, positions::Matrix{Float64}, sigma::Float64, comps::Int64)
        BasisMatrix = zeros(bins, comps)

        for i in 1:size(positions, 1)
            for j in 1:size(positions, 2)
                BasisMatrix[:,i] .+= exp.( .-(collect(1:bins) .- positions[i,j]).^2 ./ (2*sigma^2))
            end
        end

        return BasisMatrix
    end

    """
        estimatePeaks(G_BasisM::Matrix{Float64}, totalSpec::Matrix{Float64})

    Calculate estimated peak amplitudes.

    #Arguments
    -G_BasisM::Matrix{Float64}
    -totalSpec::Matrix{Float64}

    #Returns
    -A_est::Vector{Float64}     contains estimated peak amplitudes
    """
    function estimatePeaks(G_BasisM::Matrix{Float64}, totalSpec::Matrix{Float64})
        A_est = G_BasisM \ vec(totalSpec)

        return A_est
    end

    """
        reconstructSpec(G_BasisM::Matrix{Float64}, A_est::Vector{Float64})

    Apply estimated amplitudes to gaussian basis matrix and create reconstructed total spectrum.

    #Arguments
    -G_BasisM::Matrix{Float64}
    -A_est::Vector{Float64}

    #Returns
    -reconstructed::Matrix{Float64}
    """
    function reconstructSpec(G_BasisM::Matrix{Float64}, A_est::Vector{Float64})
        reconstructed = reshape(G_BasisM * A_est, 1, :)

        return reconstructed
    end



end