module SynthMassSpec

    using Random, Plots
    export compoundSpectraMatrix, totalSpecMatrix, plotSpec, gaussianBasisMatrix, estimatePeaks, reconstructSpec

    # set up random number generator for synthetic spectrum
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
    -peak_pos::Matrix{Float64}
    -mz_bins::Vector{Float64}
    -amplitudes::Matrix{Float64}
    """
    function compoundSpectraMatrix(comps::Int64, bins::Int64, sig::Float64)
        # setup vector/matrix for synthetic data
        spectra = zeros(comps, bins)
        mz_bins = collect(1.0:bins)
        peak_pos = zeros(comps, 3)           # 3 peaks per compound
        amplitudes = zeros(comps, 3)
        

        # calculate peaks for each compound
        for i in 1:comps
            for j in 1:3

                pos = rand(1:bins)
                amp = rand(50.0:180.0)

                # calculate gaussian peaks
                peak = amp .* exp.(.-((mz_bins .- pos).^2)./(2*sig^2))

                spectra[i,:] += peak
                peak_pos[i,j] = pos
                amplitudes[i,j] = amp
            end
        end

        # add noise to spectrum
        spectra += abs.(2 .* randn(comps, bins))
        
        # ; allows to access each return example: .spectra
        return (; spectra, peak_pos, mz_bins, amplitudes)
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
        # use matrix multiplication to get one total spectrum
        A = ones(1,comps)
        totalSpec = A*spec

        return totalSpec
    end

    """
        plotSpec(spec::Matrix{Float64}, bins::Int64, Title::String = "", separate=false)

    Set up plots for different spectra.

    Allow different methodes according to separate keyword:
        - seperate plots for each compound spectrum.
        - one plot combining all spectra.

    #Arguments
    -spec::Matrix{Float64}
    -bins::Int64
    -Title::String  initialy set to empty String, allows to choose title for combined spectrum
    -separate::Bool true...individual plots for each compound spectrum, false...one combined plot

    #Returns
    -plots::Vector{Plots.Plot}
    """
    function plotSpec(spec::Matrix{Float64}, bins::Int64, Title::String = "", separate=false)

        mz_bins = collect(1.0:bins)

        plots = Plots.Plot[]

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
    -positions::Matrix{Float64}     Has to be same as in initial spectrum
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