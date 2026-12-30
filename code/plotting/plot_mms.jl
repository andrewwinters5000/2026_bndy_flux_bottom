using CairoMakie, Printf
include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "interp.jl"))
# Figures of the manufactured solution test (2D snapshots, 3D extrusions, bottom topography).
# usage: julia --project=plotting plotting/plot_mms.jl [figure_dir] [all|2d|3d]
# Needs ImageMagick (`magick`) on the PATH for the 3D extrusion figures.
const D = joinpath(@__DIR__, "..", "out")
const OUT = length(ARGS) > 0 ? ARGS[1] : joinpath(@__DIR__, "..", "figures"); mkpath(OUT)
const ONLY = length(ARGS) > 1 ? ARGS[2] : "all"
const M = 21   # uniform points per direction and element for visualization
const CMAP = cgrad(["#eaf5fb", "#a9c3d3", "#55697f", "#26314a", "#2a211c", "#7d705f",
                    "#e7e2c8", "#f7e08a", "#f0a12a", "#c4520f", "#6e0d12"])
# 3D colormaps in the spirit of the talk figure
const CMAP_W = cgrad(["#a8b8ff", "#3f9bd0", "#1f6080", "#0c1a22", "#3a1008", "#8a3c28", "#f4aaa2"])
const CMAP_B = cgrad(["#24283a", "#3f6e52", "#93b874", "#e8e8ab", "#f5f1e6", "#a88c7a", "#4a2a2a"])
const LOWCLIP, HIGHCLIP = :magenta, :lime

function read_mms(dir)
    c = open(joinpath(D, dir, "coords.bin")); n, ne = read(c, Int64), read(c, Int64); N = n * n * ne
    x = Vector{Float64}(undef, N); y = similar(x); b = similar(x); read!(c, x); read!(c, y); read!(c, b); close(c)
    snaps = Tuple{Float64, Vector{Float64}}[]
    f = open(joinpath(D, dir, "snapshots.bin"))
    while !eof(f)
        t = read(f, Float64); h = Vector{Float64}(undef, N); read!(f, h); skip(f, 2 * N * 8); push!(snaps, (t, h))
    end
    close(f)
    up(v) = to_uniform(v, n, ne, M)
    return (; n, ne, x = up(x), y = up(y), b = up(b), snaps = [(t, up(h)) for (t, h) in snaps])
end

const F = uniform_faces(M, 140)
const EP = edge_paths(M, 140)
function edges2d(d)
    segs = Point2f[]
    for p in EP, k in 1:length(p)-1
        push!(segs, Point2f(d.x[p[k]], d.y[p[k]]), Point2f(d.x[p[k+1]], d.y[p[k+1]]))
    end
    segs
end

function field_plot(file, d, val, crange; label = L"\text{total water height } H", zoom = nothing, fmt = "{:.3f}", cmap = CMAP, clip = true)
    fig = Figure(size = (660, 640), fontsize = 18, figure_padding = 2)
    ax = Axis(fig[2, 1], aspect = DataAspect()); hidedecorations!(ax); hidespines!(ax)
    pts = [Point2f(d.x[i], d.y[i]) for i in eachindex(d.x)]
    kw = clip ? (; colormap = cmap, colorrange = crange, lowclip = LOWCLIP, highclip = HIGHCLIP) : (; colormap = cmap, colorrange = crange)
    mesh!(ax, pts, F; color = val, shading = NoShading, kw...)
    segs = edges2d(d)
    linesegments!(ax, segs, color = (:paleturquoise, 0.9), linewidth = 0.6)
    if zoom !== nothing
        xc, yc, w = zoom
        lines!(ax, [xc-w, xc+w, xc+w, xc-w, xc-w], [yc-w, yc-w, yc+w, yc+w, yc-w], color = :black, linewidth = 1.5)
        axi = Axis(fig[2, 1], width = Relative(0.42), height = Relative(0.42), halign = 0.97, valign = 0.03,
                   aspect = DataAspect(), backgroundcolor = :white)
        hidedecorations!(axi)
        mesh!(axi, pts, F; color = val, shading = NoShading, kw...)
        linesegments!(axi, segs, color = (:paleturquoise, 0.9), linewidth = 0.8)
        limits!(axi, xc - w, xc + w, yc - w, yc + w)
    end
    Colorbar(fig[1, 1]; vertical = false, flipaxis = true, label = label, width = Relative(0.6),
             ticks = LinearTicks(5), tickformat = fmt, kw...)
    rowgap!(fig.layout, 4)
    save(file, fig, px_per_unit = 2)
end

# 3D extrusion: water surface z = s*H above the bottom z = s*b.
# The scene and the colorbars are rendered separately, trimmed, and composed with ImageMagick.
function extrusion_plot(file, d, H, crange; s = 10.0, brange = (0.0, 0.13), azimuth = 1.42pi, elevation = 0.16pi)
    fig = Figure(size = (1800, 1400), figure_padding = 0)
    ax = Axis3(fig[1, 1], aspect = :data, azimuth = azimuth, elevation = elevation, perspectiveness = 0.25,
               protrusions = 0, viewmode = :fitzoom)
    hidedecorations!(ax); hidespines!(ax)
    ax.xypanelvisible[] = false; ax.xzpanelvisible[] = false; ax.yzpanelvisible[] = false
    pb = [Point3f(d.x[i], d.y[i], s * d.b[i]) for i in eachindex(d.x)]
    pw = [Point3f(d.x[i], d.y[i], s * H[i]) for i in eachindex(d.x)]
    mesh!(ax, pb, F; color = d.b, colormap = CMAP_B, colorrange = brange)
    mesh!(ax, pw, F; color = H, colormap = CMAP, colorrange = crange, lowclip = LOWCLIP, highclip = HIGHCLIP)
    segs = Point3f[]
    for p in EP, k in 1:length(p)-1
        push!(segs, pw[p[k]] .+ Point3f(0, 0, 2e-3), pw[p[k+1]] .+ Point3f(0, 0, 2e-3))
    end
    linesegments!(ax, segs, color = "#10105a", linewidth = 1.2)
    scene_file = tempname() * ".png"; save(scene_file, fig)
    cb = Figure(size = (620, 330), fontsize = 30, figure_padding = 30)
    Colorbar(cb[1, 1]; colormap = CMAP, colorrange = crange, lowclip = LOWCLIP, highclip = HIGHCLIP,
             vertical = false, flipaxis = true, label = L"\text{total water height } H", width = 480, height = 22,
             ticks = [0.25, 0.27, 0.29, 0.31], tickformat = "{:.2f}")
    Colorbar(cb[2, 1]; colormap = CMAP_B, colorrange = brange, vertical = false, flipaxis = true,
             label = L"\text{bottom topography } b", width = 480, height = 22, ticks = LinearTicks(4), tickformat = "{:.2f}")
    cb_file = tempname() * ".png"; save(cb_file, cb)
    run(`magick $scene_file -trim +repage -bordercolor white -border 10 $scene_file`)
    run(`magick $cb_file -trim +repage -bordercolor white -border 10 $cb_file`)
    hcb = parse(Int, read(`magick identify -format %h $cb_file`, String))
    run(`magick $scene_file -gravity north -background white -splice 0x$(round(Int, 1.0hcb)) $scene_file`)
    run(`magick $scene_file $cb_file -gravity NorthWest -geometry +0+0 -composite $file`)
    rm(scene_file); rm(cb_file)
end

findsnap(d, t) = findfirst(s -> s[1] >= t - 1e-2, d.snaps)
crashed(dir) = occursin("crashed", read(joinpath(D, dir, "summary.txt"), String))

sub = (("mms_sub_novel", "novel_ec"), ("mms_sub_hll", "hll_hll"), ("mms_sub_hll_ec", "hll_ec"),
       ("mms_sub_llf", "llf_llf"), ("mms_sub_llf_ec", "llf_ec"))

if ONLY in ("all", "2d")
    d = read_mms("mms_sub_novel")
    field_plot(joinpath(OUT, "mms_bottom.png"), d, d.b, (0.0, 0.13); label = L"\text{bottom topography } b", cmap = CMAP_B, fmt = "{:.2f}", clip = false)
    for (dir, tag) in sub
        dd = read_mms(dir); c = crashed(dir)
        k = c ? length(dd.snaps) : findsnap(dd, 4.1)
        H = dd.snaps[k][2] .+ dd.b
        zoom = c ? (dd.x[argmax(abs.(H .- 0.2548))], dd.y[argmax(abs.(H .- 0.2548))], 0.45) : nothing
        field_plot(joinpath(OUT, "mms_sub_$(tag).png"), dd, H, (0.250, 0.310); zoom)
        @printf("sub %-8s t=%.3f  H in [%.4f, %.4f]\n", tag, dd.snaps[k][1], extrema(H)...)
    end
    for (dir, tag) in (("mms_super_novel", "novel_ec"), ("mms_super_hll_ec", "hll_ec"), ("mms_super_llf_ec", "llf_ec"))
        dd = read_mms(dir); k = findsnap(dd, 6.0); H = dd.snaps[k][2] .+ dd.b
        field_plot(joinpath(OUT, "mms_super_$(tag).png"), dd, H, (0.0250, 0.0310); fmt = "{:.4f}")
        @printf("super %-8s t=%.3f  H in [%.5f, %.5f]\n", tag, dd.snaps[k][1], extrema(H)...)
    end
end

if ONLY in ("all", "3d")
    for (dir, tag) in sub
        dd = read_mms(dir); c = crashed(dir)
        k = c ? length(dd.snaps) : findsnap(dd, 4.1)
        extrusion_plot(joinpath(OUT, "mms3d_sub_$(tag).png"), dd, dd.snaps[k][2] .+ dd.b, (0.25, 0.31))
    end
end

# ---------------- discrete L2 error of H over time
if ONLY in ("all", "2d")
    rd(f) = (l = [parse.(Float64, split(s)) for s in eachline(f)]; (first.(l), last.(l)))
    list = [("novel", "novel fluxes (EC interior)"), ("hll", "HLL boundary + HLL interior"),
            ("hll_ec", "HLL boundary + EC interior"), ("llf", "LLF boundary + LLF interior"),
            ("llf_ec", "LLF boundary + EC interior")]
    styles = [:solid, :dash, :dashdot, :dot, (:dot, :dense)]
    for (reg, ttl) in (("sub", "subcritical"), ("super", "supercritical"))
        fig = Figure(size = (720, 380), fontsize = 16)
        ax = Axis(fig[1, 1], yscale = log10, yticks = DECADES, xlabel = L"t", ylabel = L"\text{discrete } L^2 \text{ error of } H", title = ttl)
        for (m, (v, lab)) in enumerate(list)
            dir = "mms_$(reg)_$(v)"
            t, e = rd(joinpath(D, dir, "error.dat"))
            lines!(ax, t, e, label = lab, linewidth = 2, linestyle = styles[m])
            crashed(dir) && scatter!(ax, [t[end]], [e[end]], marker = :xcross, markersize = 14, color = :black)
        end
        xlims!(ax, 0, 11)
        axislegend(ax, position = :rb, framevisible = true, labelsize = 13)
        save(joinpath(OUT, "mms_$(reg)_error.pdf"), fig)
    end
end
