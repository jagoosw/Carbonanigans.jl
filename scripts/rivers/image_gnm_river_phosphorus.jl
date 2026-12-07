# River phosphorus built directly from IMAGE-GNM: copies of RivR2O's yearly files in which the DIP is IMAGE-GNM's
# river P load (Beusen et al. 2016, doi:10.17026/dans-zgs-9k9m; data/image_gnm/Pload.tab, kg P yr⁻¹ per basin every
# five years of 1900–2000) at IMAGE-GNM's own mouths (data/image_gnm/mouth_coordinates.tab), and nothing else. For
# RIVER_DIR in scripts/bgc_spinup.jl (RIVER_P=total): the directory is written as ..._p_total, with DOP and POP
# variables of zeros, which the spin-up reads as PO₄ from DIP and no river DOP or POP.
#
# Why: RivR2O's DIP is this same load, but on misaligned mouths, with a ramp on other mouths and with a labile DOP
# added (notes/rivr2o_phosphorus_problems.md). IMAGE-GNM's load is of all phosphorus forms (its sources are weathering,
# wastewater, aquaculture, surface runoff and allochthonous organic matter), so all of the river phosphorus is in it
# and no organic or particulate phosphorus is added beside it.
#
# - A year's load is interpolated between the five-yearly values; after 2000 it is held at 2000's.
# - The endorheic basins (the 527 mouths of IMAGE-GNM's list that RivR2O's P list, which is of the mouths reaching the
#   ocean, does not have) are left out: 2 Gg P yr⁻¹ in all.
# - Every other variable of the files (DIC, DOC, POC, DIN) is RivR2O's, but for its few small negative loads, which are
#   set to zero (below).
#
#   julia --project=. scripts/image_gnm_river_phosphorus.jl           writes data/r2o_river_inputs_1901_2024_p_total
#   WRITE=false julia --project=. scripts/image_gnm_river_phosphorus.jl      only the table

using NCDatasets, DelimitedFiles, Printf, Statistics

source      = get(ENV, "RIVER_SOURCE", "data/r2o_river_inputs_1901_2024")
target      = get(ENV, "RIVER_TARGET", source * "_p_total")
image_dir   = get(ENV, "IMAGE_GNM", "data/image_gnm")
write_files = parse(Bool, get(ENV, "WRITE", "true"))

mouths = readdlm(joinpath(image_dir, "mouth_coordinates.tab"), ';', Float64; skipstart = 1)   # basin, °E, °N
table = readdlm(joinpath(image_dir, "Pload.tab"), ';')
image_years = Int.(table[1, 2:end])
loads = Float64.(table[2:end, 2:end]) ./ 1e3                                                   # kg → 10⁶ g P yr⁻¹, the files' unit
@assert Float64.(table[2:end, 1]) == mouths[:, 1]

# the mouths that reach the ocean: those RivR2O's P list has coordinates for
list = readdlm(joinpath(image_dir, "rivr2o_riverexports_list_P.csv"), ','; skipstart = 1)
listed = count(i -> list[i, 2] isa Number && !isnan(list[i, 2]), axes(list, 1))
ocean_mouths = Set(zip(Float64.(list[1:listed, 3]), Float64.(list[1:listed, 2])))
to_ocean = [(mouths[n, 2], mouths[n, 3]) in ocean_mouths for n in axes(mouths, 1)]

files = filter(f -> occursin(r"^rivr2o_riverinputs_\d{4}\.nc$", f), readdir(source))
lon, lat = NCDataset(ds -> (Float64.(Array(ds["lon"])), Float64.(Array(ds["lat"]))), joinpath(source, files[1]))
cells = [CartesianIndex(argmin(abs.(lon .- mouths[n, 2])), argmin(abs.(lat .- mouths[n, 3]))) for n in axes(mouths, 1)]

function image_gnm_dip(year)
    y = clamp(year, extrema(image_years)...)
    k = clamp(searchsortedlast(image_years, y), 1, length(image_years) - 1)
    w = (y - image_years[k]) / (image_years[k+1] - image_years[k])
    grid = zeros(length(lon), length(lat))
    for n in axes(loads, 1)
        to_ocean[n] && (grid[cells[n]] += (1 - w) * loads[n, k] + w * loads[n, k+1])
    end
    return grid
end

published(year) = NCDataset(joinpath(source, "rivr2o_riverinputs_$year.nc")) do ds
    load = Float64.(coalesce.(ds["DIP"][:, :], 0.0)); load[load .< 0] .= 0; load
end

north = lat .> 60
@printf("%d basins reaching the ocean, %d endorheic left out (%.1f Gg P yr⁻¹ in 1990)\n\n", count(to_ocean), count(.!to_ocean), sum(loads[.!to_ocean, findfirst(==(1990), image_years)]) / 1e3)
println("==== river PO₄ (Tg P yr⁻¹; north of 60° N in brackets): RivR2O's DIP as published → IMAGE-GNM's load at its own mouths ====")
for year in (1905, 1950, 1990, 2000, 2015)
    old, new = published(year), image_gnm_dip(year)
    @printf("%d   %.2f (%.2f) → %.2f (%.2f)\n", year, sum(old) / 1e6, sum(old[:, north]) / 1e6, sum(new) / 1e6, sum(new[:, north]) / 1e6)
end
old = mean(published(year) for year in 1985:1995); new = mean(image_gnm_dip(year) for year in 1985:1995)
println("\n==== 1985–1995 at some mouths (Gg P yr⁻¹) ====")
for (name, λ, φ) in (("Amazon", -50.25, 0.25), ("Changjiang", 120.75, 31.75), ("Mississippi", -89.25, 29.25), ("Danube", 29.75, 45.25), ("Amur", 140.75, 53.25),
                     ("Kolyma", 161.25, 69.25), ("Yenisei", 82.75, 70.25), ("Yukon", -164.75, 62.75), ("Zambezi", 36.25, -18.75), ("Nile", 31.25, 31.75))
    I = CartesianIndex(argmin(abs.(lon .- λ)), argmin(abs.(lat .- φ)))
    @printf("%-12s%9.1f → %-9.1f\n", name, old[I] / 1e3, new[I] / 1e3)
end

if write_files
    mkpath(target)
    for file in files
        year = parse(Int, match(r"\d{4}", file).match)
        cp(joinpath(source, file), joinpath(target, file); force = true)
        NCDataset(joinpath(target, file), "a") do ds
            dims = dimnames(ds["DIP"])
            ds["DIP"][:, :] = image_gnm_dip(year)
            for name in ("DOP", "POP")
                defVar(ds, name, zeros(Float32, length(lon), length(lat)), dims; attrib = ["units" => "10^6 g P yr-1",
                       "long_name" => "River $name export to the ocean: none beside the DIP, which is IMAGE-GNM's load of all phosphorus forms"])
            end
            # RivR2O's fields have a few small negative loads, where its linear anthropogenic perturbation overshoots (DIC, DOC_l and POC in
            # 1901–1904, DOC_sl from 2016, DIN up to 1994; at most 1.3 Tg C in a year): a river takes nothing out of the ocean, so they are zero
            for name in ("DIC", "DOC_l", "DOC_sl", "POC", "DIN")
                values = Array(ds[name])
                any(v -> !ismissing(v) && v < 0, values) || continue
                ds[name][:, :] = map(v -> !ismissing(v) && v < 0 ? zero(v) : v, values)
            end
            ds.attrib["phosphorus"] = "DIP is IMAGE-GNM's river P load (Beusen et al. 2016) at IMAGE-GNM's own mouths, interpolated between its five-yearly " *
                                      "values and held after 2000, the endorheic basins left out; OAEMIP scripts/image_gnm_river_phosphorus.jl"
        end
    end
    @info "wrote $(length(files)) files to $target"
end
