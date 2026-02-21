"""
    DrumsGUI

Interactive drum simulation GUI using GLMakie.
"""
module DrumsGUI

using GLMakie
using Ferrite
using Drums
using FFTW
# Explicit imports to avoid potential loading issues
using Drums: SquareGeometry, RectangleGeometry, CircleGeometry, RegularNGonGeometry,
             CustomGeometry, EllipseGeometry, IsospectralGeometry, PolygonGeometry

export launch_gui

# ── Audio playback helper ────────────────────────────────────────────────

"""Play a signal by writing a temp WAV and opening with system player."""
function _play_audio(signal::Vector{Float64}, sr::Int)
    tmp = tempname() * ".wav"
    write_wav(signal, tmp; sample_rate=sr)
    @async begin
        try
            if Sys.islinux()
                # Try PulseAudio first, then ALSA
                try
                    run(`paplay $tmp`)
                catch
                    run(`aplay -q $tmp`)
                end
            elseif Sys.isapple()
                run(`afplay $tmp`)
            elseif Sys.iswindows()
                run(`powershell -c "(New-Object Media.SoundPlayer '$tmp').PlaySync()"`)
            end
        catch e
            @warn "Audio playback failed" exception=e
        finally
            rm(tmp; force=true)
        end
    end
end

# ── Analysis Helpers ───────────────────────────────────────────────────────

function freq_to_note(f)
    f > 0 || return "N/A"
    n_midi = 12 * log2(f / 440) + 69
    n_idx = round(Int, n_midi)
    note_names = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]
    name = note_names[mod(n_idx, 12) + 1]
    octave = div(n_idx, 12) - 1
    return "$name$octave"
end

function identify_chord(freqs)
    isempty(freqs) && return ("", Float64[])
    
    # 1. Extract chroma
    chroma = Set{Int}()
    for f in freqs
        n_midi = round(Int, 12 * log2(f / 440) + 69)
        push!(chroma, mod(n_midi, 12))
    end
    
    shapes = Dict(
        "Maj" => [0, 4, 7], "Min" => [0, 3, 7], "Dim" => [0, 3, 6], "Aug" => [0, 4, 8],
        "7" => [0, 4, 7, 10], "Maj7"=> [0, 4, 7, 11], "Min7"=> [0, 3, 7, 10]
    )
    
    best_score = -999.0
    best_name = "..."
    best_root = 0
    best_shape = Int[]
    
    note_names = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]
    
    for root in 0:11
        rel_chroma = Set(mod(c - root, 12) for c in chroma)
        for (name, shape) in shapes
            matches = count(x -> x in rel_chroma, shape)
            extra = length(rel_chroma) - matches
            score = matches - 0.5 * extra
            if score > best_score
                best_score = score
                best_name = "$(note_names[root+1]) $name"
                best_root = root
                best_shape = shape
            end
        end
    end
    
    if best_score <= 1.5
        return ("...", Float64[])
    end

    # 2. Reconstruct frequencies near the fundamental
    ref_f = freqs[1]
    ref_midi = round(Int, 12 * log2(ref_f / 440) + 69)
    
    chord_freqs = Float64[]
    for iv in best_shape
        # Target chroma: (root + iv) % 12
        target_chroma = mod(best_root + iv, 12)
        
        # Find octave closest to ref_midi
        # d_midi = target_chroma - mod(ref_midi, 12)
        # if d_midi > 6; d_midi -= 12; end
        # if d_midi < -6; d_midi += 12; end
        # n = ref_midi + d_midi? No, that's just nearest note.
        # We want the nearest note with that chroma.
        
        # Simple search in +/- 1 octave
        candidates = [target_chroma + 12*(div(ref_midi, 12) + o) for o in -1:1]
        best_n = candidates[argmin(abs.(candidates .- ref_midi))]
        
        push!(chord_freqs, 440.0 * 2^((best_n - 69)/12))
    end
    
    sort!(chord_freqs)
    return (best_name, chord_freqs)
end

function play_chord(freqs; duration=1.0, sr=44100)
    isempty(freqs) && return
    t = range(0, duration, length=round(Int, duration*sr))
    sig = zeros(length(t))
    for f in freqs
        sig .+= sin.(2π * f .* t) .* exp.(-3.0 .* t) # Simple decay
    end
    max_val = maximum(abs, sig)
    if max_val > 0
        sig ./= max_val
    end
    _play_audio(sig, sr)
end

function find_peaks(y; threshold=-40, n_max=5)
    idxs = Int[]
    for i in 2:length(y)-1
        if y[i] > y[i-1] && y[i] > y[i+1] && y[i] > threshold
            push!(idxs, i)
        end
    end
    sort!(idxs, by=i->y[i], rev=true)
    return idxs[1:min(length(idxs), n_max)]
end

# ── Main GUI ─────────────────────────────────────────────────────────────

"""
    launch_gui()

Open the interactive drum simulator window.
Click on the mesh to strike the drum and hear it immediately.
"""
function launch_gui()
    # ── JIT warmup ───────────────────────────────────────────────────
    println("  Warming up JIT (one-time cost)...")
    let
        g = build_grid(SquareGeometry(0.1); nel_per_side=3)
        f = assemble_matrices(g)
        nf = length(f.free_dofs_idx)
        m = solve_modes(f.K, f.M, f.free_dofs_idx; n_modes=min(5, nf - 2))
        p = SynthesisParams(duration=0.01)
        synthesize(m, f, (0.0, 0.0), (0.0, 0.0), p)
    end
    println("  Warmup done.")

    # ── Figure layout ────────────────────────────────────────────────
    fig = Figure(size=(1100, 800), figure_padding=20)

    # Left controls column
    controls = fig[1:2, 1] = GridLayout(tellwidth=true, tellheight=false)

    # Right main plot (Drum)
    ax = Axis(fig[1, 2],
        title="Drum Membrane  (click to strike!)",
        xlabel="x (m)", ylabel="y (m)",
        aspect=DataAspect())

    # Bottom right plot (Spectrum)
    chord_text = Observable("...")
    ax_spec = Axis(fig[2, 2],
        title = @lift("Frequency Spectrum - Chord: $($chord_text)"),
        xlabel="Frequency (Hz)", ylabel="Magnitude (dB)",
        xticks = WilkinsonTicks(20; k_min=5, k_max=25),
        xminorticksvisible = true,
        xminorticks = IntervalsBetween(5))
    
    # Hide y-ticks for cleaner look? No, dB is useful.
    # Set limits for frequency (0 to 1500 Hz as requested)
    xlims!(ax_spec, 0, 1500)
    ylims!(ax_spec, -60, 0) # Normalized dB

    # Spectrum data obs
    spec_freqs = Observable(Float64[])
    spec_mags  = Observable(Float64[])
    
    stem!(ax_spec, spec_freqs, spec_mags, color=:orange)

    # Peak labels
    peak_pos = Observable(Point2f[])
    peak_str = Observable(String[])
    text!(ax_spec, peak_pos, text=peak_str, align=(:center, :bottom))

    # Disable default interactions so clicks only trigger strikes
    deregister_interaction!(ax, :rectanglezoom)
    deregister_interaction!(ax, :scrollzoom)
    deregister_interaction!(ax, :dragpan)
    deregister_interaction!(ax, :limitreset)

    colsize!(fig.layout, 1, Fixed(280))

    row = Ref(1)
    function next_row()
        r = row[]
        row[] += 1
        return r
    end

    Label(controls[next_row(), 1:4], text="Drums.jl", fontsize=22, halign=:center)

    # ── Geometry selector ────────────────────────────────────────────
    Label(controls[next_row(), 1:3], text="Geometry:", halign=:left)
    r = next_row()
    square_btn = Button(controls[r, 1], label="Square")
    rect_btn   = Button(controls[r, 2], label="Rect")
    tri_btn    = Button(controls[r, 3], label="Triangle")
    
    r2 = next_row()
    circle_btn  = Button(controls[r2, 1], label="Circle")
    poly_btn    = Button(controls[r2, 2], label="Polygon")
    custom_btn  = Button(controls[r2, 3], label="Custom")
    
    r3 = next_row()
    ellipse_btn = Button(controls[r3, 1], label="Ellipse")
    iso_btn     = Button(controls[r3, 2:3], label="Isospectral")

    active_geom = Observable("Square")

    Label(controls[next_row(), 1], text="Size / a (m):", halign=:right)
    size_tb = Textbox(controls[row[]-1, 2:4], stored_string="0.3",
        validator=Float64, defocus_on_submit=true)

    Label(controls[next_row(), 1], text="Height / b (m):", halign=:right)
    height_tb = Textbox(controls[row[]-1, 2:4], stored_string="0.2",
        validator=Float64, defocus_on_submit=true)
        
    Label(controls[next_row(), 1], text="N Edges (Poly):", halign=:right)
    n_tb = Textbox(controls[row[]-1, 2:4], stored_string="5",
        validator=Int, defocus_on_submit=true)

    Label(controls[next_row(), 1], text="Mesh density:", halign=:right)
    mesh_tb = Textbox(controls[row[]-1, 2:4], stored_string="20",
        validator=Int, defocus_on_submit=true)

    # .msh file path (always present, used only for Custom)
    Label(controls[next_row(), 1], text=".msh path:", halign=:right)
    path_tb = Textbox(controls[row[]-1, 2:4], stored_string="",
        placeholder="path/to/mesh.msh", defocus_on_submit=true)

    rebuild_btn = Button(controls[next_row(), 1:2], label="Rebuild Mesh")
    finish_draw_btn = Button(controls[row[]-1, 3], label="Finish Draw")
    undo_draw_btn = Button(controls[row[]-1, 4], label="Undo")

    # ── Physics parameters ───────────────────────────────────────────
    Label(controls[next_row(), 1:4], text="--  Parameters  --", halign=:center)

    Label(controls[next_row(), 1], text="Velocity (m/s):", halign=:right)
    vel_tb = Textbox(controls[row[]-1, 2:4], stored_string="1.0",
        validator=Float64, defocus_on_submit=true)

    Label(controls[next_row(), 1], text="Tension (N/m):", halign=:right)
    tension_tb = Textbox(controls[row[]-1, 2:4], stored_string="200.0",
        validator=Float64, defocus_on_submit=true)

    Label(controls[next_row(), 1], text="Damping (α₀):", halign=:right)
    damp_tb = Textbox(controls[row[]-1, 2:4], stored_string="5.0",
        validator=Float64, defocus_on_submit=true)

    Label(controls[next_row(), 1], text="Freq Damp (α₁):", halign=:right)
    alpha1_tb = Textbox(controls[row[]-1, 2:4], stored_string="0.0",
        validator=Float64, defocus_on_submit=true)

    Label(controls[next_row(), 1], text="Strike Width (δ):", halign=:right)
    strike_width_tb = Textbox(controls[row[]-1, 2:4], stored_string="0.05",
        validator=Float64, defocus_on_submit=true)

    Label(controls[next_row(), 1], text="Modes:", halign=:right)
    modes_tb = Textbox(controls[row[]-1, 2:4], stored_string="80",
        validator=Int, defocus_on_submit=true)

    Label(controls[next_row(), 1], text="Duration (s):", halign=:right)
    dur_tb = Textbox(controls[row[]-1, 2:4], stored_string="2.0",
        validator=Float64, defocus_on_submit=true)
        
    # Play Chord Button
    play_chord_btn = Button(controls[next_row(), 1:4], label="Play Detect. Chord")
    current_chord_notes = Observable(Float64[])
    
    on(play_chord_btn.clicks) do _
        notes = current_chord_notes[]
        if isempty(notes)
            status_text[] = "No chord detected"
        else
            status_text[] = "Playing chord..."
            play_chord(notes)
            status_text[] = "Ready"
        end
    end

    # ── Pickup ───────────────────────────────────────────────────────
    Label(controls[next_row(), 1:4], text="--  Pickup  --", halign=:center)

    Label(controls[next_row(), 1], text="Pickup X:", halign=:left)
    pickup_x_tb = Textbox(controls[row[]-1, 2:4], stored_string="0.0",
        validator=Float64, defocus_on_submit=true)

    Label(controls[next_row(), 1], text="Pickup Y:", halign=:left)
    pickup_y_tb = Textbox(controls[row[]-1, 2:4], stored_string="0.0",
        validator=Float64, defocus_on_submit=true)

    # ── Buttons ──────────────────────────────────────────────────────
    export_btn = Button(controls[next_row(), 1:4], label="Export WAV")

    # ── Status ───────────────────────────────────────────────────────
    status_text = Observable("Ready")
    Label(controls[next_row(), 1:4], @lift("Status: " * $(status_text)),
          fontsize=12, halign=:left, color=:gray50)

    # ── Helper to read textbox as number ─────────────────────────────
    _parse_tb(tb, T, default) = try
        parse(T, tb.displayed_string[])
    catch
        default
    end

    # ── State ────────────────────────────────────────────────────────
    grid_obs  = Observable{Any}(nothing)
    fem_obs   = Observable{Any}(nothing)
    modes_obs = Observable{Any}(nothing)
    geom_obs  = Observable{Any}(nothing)
    mesh_bbox = Observable((xmin=0.0, xmax=0.0, ymin=0.0, ymax=0.0))

    strike_pos     = Observable(Point2f(0.0, 0.0))
    strike_visible = Observable(false)

    poly_data = Observable(Vector{Point2f}[])

    is_playing = Observable(false)
    drawing_mode = Observable(false)    # True when user is drawing a polygon
    drawing_pts = Observable(Point2f[])  # Vertices being drawn

    # ── Geometry buttons ─────────────────────────────────────────────
    on(square_btn.clicks) do _
        active_geom[] = "Square"
    end
    on(rect_btn.clicks) do _
        active_geom[] = "Rectangle"
    end
    on(tri_btn.clicks) do _
        active_geom[] = "Triangle"
    end
    on(circle_btn.clicks) do _
        active_geom[] = "Circle"
    end
    on(poly_btn.clicks) do _
        active_geom[] = "Polygon"
    end
    on(custom_btn.clicks) do _
        active_geom[] = "Custom"
        # Enter drawing mode
        drawing_mode[] = true
        drawing_pts[] = Point2f[]
        status_text[] = "Drawing: click to add vertices, then Finish Draw"
    end
    on(ellipse_btn.clicks) do _
        active_geom[] = "Ellipse"
    end
    on(iso_btn.clicks) do _
        active_geom[] = "Isospectral"
    end

    # ── Rebuild function ─────────────────────────────────────────────
    function do_rebuild()
        status_text[] = "Building mesh..."
        try

        s = _parse_tb(size_tb, Float64, 0.3)
        nel = _parse_tb(mesh_tb, Int, 20)
        n_edges = _parse_tb(n_tb, Int, 5)
        println("DEBUG: Rebuild triggered. Geom=$(active_geom[]), N=$n_edges, Size=$s")

        geom = if active_geom[] == "Circle"
            CircleGeometry(s)
        elseif active_geom[] == "Rectangle"
            h = _parse_tb(height_tb, Float64, 0.2)
            RectangleGeometry(s, h)
        elseif active_geom[] == "Triangle"
            RegularNGonGeometry(3, s)
        elseif active_geom[] == "Polygon"
            RegularNGonGeometry(n_edges, s)
        elseif active_geom[] == "Ellipse"
            b = _parse_tb(height_tb, Float64, 0.2)
            EllipseGeometry(s, b)
        elseif active_geom[] == "Isospectral"
            IsospectralGeometry(nel)
        elseif active_geom[] == "Custom"
            msh_path = path_tb.displayed_string[]
            if isempty(msh_path) || !isfile(msh_path)
                status_text[] = "Error: must provide valid .msh file"
                return
            end
            CustomGeometry(msh_path)
        else
            SquareGeometry(s)
        end
        geom_obs[] = geom

        # Build grid(s)
        grid = nothing
        all_polys = Vector{Point2f}[]
        all_nodes = Matrix{Float64}(undef, 0, 2)
        
        if geom isa IsospectralGeometry
            grid1, grid2 = build_grid(geom)
            grid = grid1  # Use first grid for FEM/modes/strike
            
            for g in (grid1, grid2)
                raw = mesh_polygons(g)
                append!(all_polys, [Point2f.(p) for p in raw])
                nc = mesh_nodes(g)
                all_nodes = vcat(all_nodes, nc)
            end
        elseif geom isa CustomGeometry
            grid = build_grid(geom)
            raw = mesh_polygons(grid)
            all_polys = [Point2f.(p) for p in raw]
            all_nodes = mesh_nodes(grid)
        else
            grid = build_grid(geom; nel_per_side=Int(nel))
            raw = mesh_polygons(grid)
            all_polys = [Point2f.(p) for p in raw]
            all_nodes = mesh_nodes(grid)
        end
        grid_obs[] = grid

        poly_data[] = all_polys

        # Axis limits from node coordinates
        xmin, xmax = extrema(all_nodes[:, 1])
        ymin, ymax = extrema(all_nodes[:, 2])
        mesh_bbox[] = (xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax)
        pad = max(xmax - xmin, ymax - ymin) * 0.1
        limits!(ax, xmin - pad, xmax + pad, ymin - pad, ymax + pad)

        status_text[] = "Assembling FEM..."
        fem = assemble_matrices(grid)
        fem_obs[] = fem

        status_text[] = "Solving modes..."
        n_free = length(fem.free_dofs_idx)
        n_modes_req = _parse_tb(modes_tb, Int, 80)
        n_modes_actual = min(n_modes_req, n_free - 2)
        modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=n_modes_actual)
        modes_obs[] = modes

        strike_visible[] = false
        status_text[] = "Ready -- click mesh to strike!"
        catch e
            println("Error in do_rebuild: $e")
            showerror(stderr, e, catch_backtrace())
            status_text[] = "Error: $(e)"
        end
    end

    # ── Draw mesh ────────────────────────────────────────────────────
    poly!(ax, poly_data, color=:aliceblue, strokecolor=:steelblue, strokewidth=0.5)

    # Drawing preview overlay
    drawing_lines = @lift begin
        pts = $(drawing_pts)
        if length(pts) >= 2
            [Point2f(pts[i]) for i in 1:length(pts)]  # polyline
        else
            Point2f[]
        end
    end
    lines!(ax, drawing_lines, color=:orange, linewidth=2)
    scatter!(ax, drawing_pts, color=:orange, markersize=10, marker=:circle)

    # Strike marker
    scatter!(ax, @lift([$(strike_pos)]),
        color=:red, markersize=15, marker=:cross,
        visible=strike_visible)

    # ── Synthesize & play helper ─────────────────────────────────────
    function do_strike(x, y)
        try
            modes = modes_obs[]
            fem = fem_obs[]
            geom = geom_obs[]
            (isnothing(modes) || isnothing(fem) || isnothing(geom)) && return

            # robust check: is the point inside any element?
            # PointEvalHandler returns 'nothing' for cells if point is outside
            println("Click at: ($x, $y)")
            # Use Ferrite.Vec explicitly to avoid GLMakie ambiguity
            pt_vec = Ferrite.Vec(x, y)
            peh = PointEvalHandler(fem.dh.grid, [pt_vec]; warn=false)
            cell = peh.cells[1]
            println("  -> PEH.cells[1]: $cell")
            if cell === nothing
                println("  -> Outside mesh!")
                return
            end

            is_playing[] && return
            is_playing[] = true

            strike_pos[] = Point2f(x, y)
            strike_visible[] = true

            px = _parse_tb(pickup_x_tb, Float64, 0.0)
            py = _parse_tb(pickup_y_tb, Float64, 0.0)

            strike_delta = _parse_tb(strike_width_tb, Float64, 0.05)
            spatial_fn = let δ = strike_delta, sx = Float64(x), sy = Float64(y)
                (pt) -> begin
                    dx = pt[1] - sx
                    dy = pt[2] - sy
                    r = sqrt(dx*dx + dy*dy)
                    r < δ ? exp(-1.0 / (1.0 - (r/δ)^2)) : 0.0
                end
            end

            params = SynthesisParams(
                T      = _parse_tb(tension_tb, Float64, 200.0),
                v0     = _parse_tb(vel_tb, Float64, 1.0),
                alpha0 = _parse_tb(damp_tb, Float64, 5.0),
                alpha1 = _parse_tb(alpha1_tb, Float64, 0.0),
                duration = _parse_tb(dur_tb, Float64, 2.0),
                spatial_mask = spatial_fn,
            )

            status_text[] = "Synthesizing..."
            signal = synthesize(modes, fem,
                (Float64(x), Float64(y)),
                (px, py),
                params)

            status_text[] = "Playing..."
            println("  -> Synthesized signal length: $(length(signal)). calling _play_audio...")
            _play_audio(signal, params.sample_rate)
            
            # Update Spectrum
            # Use @async or main thread? Makie observables should be updated on main thread usually? 
            # Or at least safe to do.
            # Perform FFT
            F = rfft(signal)
            freqs = rfftfreq(length(signal), params.sample_rate)
            mag = abs.(F)
            max_mag = maximum(mag)
            mag_db = 20 .* log10.(mag ./ max_mag .+ 1e-6) # Normalize to 0 dB peak, avoid log(0)
            
            # Clip to relevant range (slightly more than plot limit for panning)
            mask = freqs .< 2000
            f_masked = freqs[mask]
            m_masked = mag_db[mask]
            spec_freqs[] = f_masked
            spec_mags[]  = m_masked
            
            # Find peaks
            p_idxs = find_peaks(m_masked; threshold=-30, n_max=5)
            
            p_points = Point2f[]
            p_labels = String[]
            peak_freqs = Float64[]
            
            for idx in p_idxs
                f = f_masked[idx]
                m = m_masked[idx]
                note = freq_to_note(f)
                push!(p_points, Point2f(f, m))
                push!(p_labels, "$(round(Int, f))Hz\n$note")
                push!(peak_freqs, f)
            end
            
            peak_str[] = p_labels
            
            # Identify chord
            # Now returns (name, notes)
            chord_name, c_notes = identify_chord(peak_freqs)
            chord_text[] = isempty(chord_name) ? "..." : chord_name
            current_chord_notes[] = c_notes

            status_text[] = "Ready"
            is_playing[] = false
        catch e
            println("Error in do_strike: $e")
            showerror(stderr, e, catch_backtrace())
            status_text[] = "Error: $(e)"
            is_playing[] = false
        end
    end

    # ── Mouse click on axis → strike or draw ─────────────────────────
    on(events(ax.scene).mousebutton) do event
        if event.button == Mouse.left && event.action == Mouse.press
            is_mouseinside(ax.scene) || return
            mp = mouseposition(ax.scene)
            
            if drawing_mode[]
                # Add vertex to drawing
                pts = copy(drawing_pts[])
                push!(pts, Point2f(mp[1], mp[2]))
                drawing_pts[] = pts
                status_text[] = "Drawing: $(length(pts)) vertices (click more or Finish Draw)"
            else
                @async do_strike(mp[1], mp[2])
            end
        end
    end

    # ── Finish drawing button ────────────────────────────────────────
    on(finish_draw_btn.clicks) do _
        if !drawing_mode[]
            return
        end
        pts = drawing_pts[]
        if length(pts) < 3
            status_text[] = "Need at least 3 vertices to finish polygon"
            return
        end
        drawing_mode[] = false
        # Convert to PolygonGeometry and rebuild
        polygon_points = [(Float64(p[1]), Float64(p[2])) for p in pts]
        active_geom[] = "DrawnPolygon"  # Special state
        drawing_pts[] = Point2f[]  # Clear preview
        @async try
            status_text[] = "Building mesh from drawn polygon..."
            nel = _parse_tb(mesh_tb, Int, 20)
            geom = PolygonGeometry(polygon_points)
            geom_obs[] = geom
            grid = build_grid(geom; nel_per_side=nel)
            grid_obs[] = grid
            raw = mesh_polygons(grid)
            poly_data[] = [Point2f.(p) for p in raw]
            nc = mesh_nodes(grid)
            xmin, xmax = extrema(nc[:, 1])
            ymin, ymax = extrema(nc[:, 2])
            mesh_bbox[] = (xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax)
            pad = max(xmax - xmin, ymax - ymin) * 0.1
            limits!(ax, xmin - pad, xmax + pad, ymin - pad, ymax + pad)
            
            status_text[] = "Assembling FEM..."
            fem = assemble_matrices(grid)
            fem_obs[] = fem
            
            status_text[] = "Solving modes..."
            n_free = length(fem.free_dofs_idx)
            n_modes_req = _parse_tb(modes_tb, Int, 80)
            n_modes_actual = min(n_modes_req, n_free - 2)
            modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=n_modes_actual)
            modes_obs[] = modes
            
            strike_visible[] = false
            status_text[] = "Ready -- click mesh to strike!"
        catch e
            println("Error in finish draw: $e")
            showerror(stderr, e, catch_backtrace())
            status_text[] = "Error: $(e)"
        end
    end

    # ── Undo drawing button ──────────────────────────────────────────
    on(undo_draw_btn.clicks) do _
        if drawing_mode[]
            pts = copy(drawing_pts[])
            if !isempty(pts)
                pop!(pts)
                drawing_pts[] = pts
                status_text[] = "Drawing: $(length(pts)) vertices"
            end
        end
    end

    # ── Rebuild on button ────────────────────────────────────────────
    on(rebuild_btn.clicks) do _
        @async try
            do_rebuild()
        catch e
            status_text[] = "Error: $(sprint(showerror, e))"
        end
    end

    # ── Export button ────────────────────────────────────────────────
    on(export_btn.clicks) do _
        @async try
            modes = modes_obs[]
            fem = fem_obs[]
            if isnothing(modes) || isnothing(fem)
                status_text[] = "Build mesh first!"
                return
            end

            sp = strike_pos[]

            px = _parse_tb(pickup_x_tb, Float64, 0.0)
            py = _parse_tb(pickup_y_tb, Float64, 0.0)

            sp_x, sp_y = Float64(sp[1]), Float64(sp[2])
            strike_delta = _parse_tb(strike_width_tb, Float64, 0.05)
            spatial_fn = let δ = strike_delta, sx = sp_x, sy = sp_y
                (pt) -> begin
                    dx = pt[1] - sx
                    dy = pt[2] - sy
                    r = sqrt(dx*dx + dy*dy)
                    r < δ ? exp(-1.0 / (1.0 - (r/δ)^2)) : 0.0
                end
            end

            params = SynthesisParams(
                T      = _parse_tb(tension_tb, Float64, 200.0),
                v0     = _parse_tb(vel_tb, Float64, 1.0),
                alpha0 = _parse_tb(damp_tb, Float64, 5.0),
                alpha1 = _parse_tb(alpha1_tb, Float64, 0.0),
                duration = _parse_tb(dur_tb, Float64, 2.0),
                spatial_mask = spatial_fn,
            )

            status_text[] = "Synthesizing..."
            signal = synthesize(modes, fem,
                (Float64(sp[1]), Float64(sp[2])),
                (px, py),
                params)

            outpath = joinpath(pwd(), "drum_output.wav")
            write_wav(signal, outpath; sample_rate=params.sample_rate)
            status_text[] = "Saved: $outpath"
        catch e
            status_text[] = "Error: $(sprint(showerror, e))"
        end
    end

    # ── Initial build ────────────────────────────────────────────────
    @async try
        do_rebuild()
    catch e
        status_text[] = "Error: $(sprint(showerror, e))"
    end

    display(fig)
    return fig
end

end # module
