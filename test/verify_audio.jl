
# test/verify_audio.jl
using Test
using Drums

# Mock GLMakie to avoid display issues? 
# DrumsGUI loads GLMakie. If it fails, we can't test easily.
# Assuming standard GLMakie works in headless or just warns.

include("../src/GUI.jl")
using .DrumsGUI

@testset "Real-time Audio Engine" begin
    println("Initializing AudioContext...")
    ctx = DrumsGUI.AudioContext()
    
    # 1. Start audio thread with mock output
    # pipe output to /dev/null
    cmd = pipeline(`cat`, stdout=devnull)
    DrumsGUI.start_audio_thread(ctx; cmd=cmd)
    
    @test ctx.running == true
    sleep(0.5) # Let it spin up
    
    # 2. Inject Physics Data
    println("Injecting Physics Data...")
    n_modes = 5
    ctx.eigenvalues = collect(range(100.0, 1000.0, length=n_modes))
    # Mock eigenvectors (identity for simplicity)
    ctx.full_modes = zeros(Float64, n_modes, n_modes) 
    for i in 1:n_modes; ctx.full_modes[i,i] = 1.0; end
    
    # We need a PointEvalHandler to make "is_dragging" work.
    # Mocking PEH is hard because it's a Ferrite struct.
    # But we can test the "Idle" state first.
    
    sleep(0.5)
    # Check if states are initialized
    @test size(ctx.states, 1) == n_modes
    @test all(ctx.states .== 0) # Should be zero if no forcing
    
    # 3. Simulate Drag (without PEH)
    # If PEH is missing, loop should handle it gracefully (no forcing).
    ctx.is_dragging = true
    ctx.mouse_pos = (0.5, 0.5)
    sleep(0.2)
    @test ctx.running == true
    
    println("Audio thread survived without PEH.")
    
    # 4. Cleanup
    ctx.running = false
    sleep(0.2)
    @test typeof(ctx.stream) <: IO
    # Note: process might still be closing
end
