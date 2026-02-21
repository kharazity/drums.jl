"""
    Export

Writes synthesized membrane waveforms to `.wav` files.
"""
module Export

using WAV

export write_wav

"""
    write_wav(signal, filename; sample_rate=44100)

Write a mono audio signal to a `.wav` file.

# Arguments
- `signal::Vector{Float64}`: audio samples in [-1, 1]
- `filename::String`: output path (e.g., "drum.wav")
- `sample_rate::Int`: samples per second (default 44100)
"""
function write_wav(signal::Vector{Float64}, filename::String; sample_rate::Int=44100)
    isempty(signal) && throw(ArgumentError("signal must not be empty"))
    WAV.wavwrite(signal, filename; Fs=sample_rate)
    return filename
end

end # module
