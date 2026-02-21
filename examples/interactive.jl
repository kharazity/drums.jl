#!/usr/bin/env julia
# Interactive Drum Simulator
#
# Launch the GLMakie GUI to explore drum sounds interactively.
#
# Usage:
#     julia --project=@. examples/interactive.jl

using Drums
using GLMakie

include(joinpath(@__DIR__, "..", "src", "GUI.jl"))
using .DrumsGUI

println("Launching Drums.jl interactive simulator...")
println("  • Select geometry and click 'Rebuild' to generate mesh")
println("  • Click on the mesh to set strike position")
println("  • Adjust sliders and click 'Play' to hear the drum")
println("  • Toggle 'Set Pickup' to place a pickup microphone position")
println()

launch_gui()

# Keep the window open
println("Press Enter to close...")
readline()
