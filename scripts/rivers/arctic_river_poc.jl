# The Arctic rivers' particulate organic carbon in the RivR2O river files, scaled to the measured exports.
#
# RivR2O's POC (Liu et al. 2024's synthesis of land models, less the anthropogenic perturbation of Tian et al. 2023 and
# a buried fraction) is about four times the measured export of the Arctic rivers: 21.8 Tg C yr⁻¹ over the pan-Arctic
# watershed against 4.4 measured, the Yenisey alone 6.2 against 0.23. bgc_spinup.jl puts the river POC's carbon into
# DIC, so the excess is DIC without alkalinity entering the Arctic.
#
# The measurements are the ArcticGRO fluxes of 2012–2019 (Behnke et al. 2023, PNAS 120, e2209883120, Table 2; their
# total agrees with McClelland et al. 2016's 3055 Gg yr⁻¹ for 2003–2012). They cover a few years of a product that runs
# from 1901 to 2024, so they set the level and RivR2O keeps the history: each river's POC is multiplied in every year by
#
#     factor = measured export ÷ RivR2O's mean POC at the river's cell over the measured years (2012–2019)
#
# - the six ArcticGRO rivers (Ob, Yenisey, Lena, Kolyma, Yukon, Mackenzie): each its own factor;
# - the other rivers of the pan-Arctic watershed (mouths north of 66° N, the White Sea, the Bering Sea 60–66° N, Hudson
#   Bay and Strait): one factor, the measured pan-Arctic export less the six rivers' (4391 − 2942 Gg yr⁻¹) ÷ RivR2O's
#   POC of those rivers;
# - the dammed rivers (the Yenisey: Irkutsk 1956, Bratsk 1961–67, Krasnoyarsk 1967–72; the Ob: Novosibirsk 1957–59,
#   Bukhtarma 1960): their measured export has the reservoirs' trapping in it, which the years before the dams did not,
#   so their own factor applies from 1950 on, and before 1950 they take the Lena's factor (the undammed neighbour;
#   PRE_DAM, below, chooses otherwise). The step at 1950 is abrupt: the dams filled over 1956–1972.
# Everything else, and every other variable, is unchanged.
#
#   julia --project=<environment with NCDatasets> scripts/arctic_river_poc.jl
#
# RIVER_SOURCE (default data/r2o_river_inputs_1901_2024_p_total_alk_gems) is read, RIVER_TARGET (default the source
# with _poc_arctic appended) written; WRITE=false only prints the factors and totals.

using NCDatasets, Printf, Statistics

source      = get(ENV, "RIVER_SOURCE", "data/r2o_river_inputs_1901_2024_p_total_alk_gems")
target      = get(ENV, "RIVER_TARGET", source * "_poc_arctic")
write_files = parse(Bool, get(ENV, "WRITE", "true"))
pre_dam     = get(ENV, "PRE_DAM", "Lena")   # the river whose factor the dammed rivers take before `dam_year`, or "none" for no scaling
dam_year    = 1950
measured_years = 2012:2019

# name, the cell's longitude and latitude (the cell of the river's load in RivR2O's list), measured POC export (Gg C yr⁻¹)
rivers = [("Ob",        69.25,   66.75, 615.0),
          ("Yenisey",   82.25,   71.25, 227.0),
          ("Lena",      127.25,  73.25, 875.0),
          ("Kolyma",    161.25,  69.25, 158.0),
          ("Yukon",     -164.75, 62.75, 575.0),
          ("Mackenzie", -134.75, 69.25, 656.0)]
dammed = ("Ob", "Yenisey")
six_rivers_measured, pan_arctic_measured = 2942.0, 4391.0   # Gg C yr⁻¹; the six rivers' total is the paper's (its Mackenzie mean is of 6 years)

hudson(λ, φ) = -96 <= λ <= -64 && 51 <= φ <= 66 && !(λ > -70 && φ < 58)   # Hudson Bay, James Bay, Hudson Strait, Ungava Bay
white(λ, φ)  = 32 <= λ <= 45 && 63.5 <= φ <= 66
bering(λ, φ) = (λ <= -155 || λ >= 170) && 60 <= φ <= 66
pan_arctic(λ, φ) = φ > 66 || white(λ, φ) || bering(λ, φ) || hudson(λ, φ)

file(year) = "rivr2o_riverinputs_$year.nc"
years = sort([parse(Int, match(r"(\d{4})\.nc$", f)[1]) for f in readdir(source) if occursin(r"rivr2o_riverinputs_\d{4}\.nc$", f)])
lon, lat = NCDataset(ds -> (Float64.(Array(ds["lon"])), Float64.(Array(ds["lat"]))), joinpath(source, file(first(years))))
poc(year) = NCDataset(ds -> Float64.(coalesce.(Array(ds["POC"]), 0.0)), joinpath(source, file(year)))   # 10⁶ g C yr⁻¹ = Mg C yr⁻¹ per cell

cells = [CartesianIndex(argmin(abs.(lon .- λ)), argmin(abs.(lat .- φ))) for (_, λ, φ, _) in rivers]
all(abs(lon[I[1]] - r[2]) < 0.01 && abs(lat[I[2]] - r[3]) < 0.01 for (I, r) in zip(cells, rivers)) || error("a river's cell is not on the grid")
region = [pan_arctic(lon[i], lat[j]) for i in eachindex(lon), j in eachindex(lat)]
all(region[I] for I in cells) || error("one of the six rivers is outside the pan-Arctic mask")
others = copy(region); others[cells] .= false

reference = mean(poc(year) for year in measured_years)          # Mg C yr⁻¹
all(reference[cells] .> 0) || error("one of the six rivers has no POC at its cell")
factors = [measured * 1e3 / reference[I] for ((_, _, _, measured), I) in zip(rivers, cells)]
others_factor = (pan_arctic_measured - six_rivers_measured) * 1e3 / sum(reference[others])
pre_dam_factor = pre_dam == "none" ? 1.0 : factors[findfirst(r -> r[1] == pre_dam, rivers)]

println("==== factors: measured export (Behnke et al. 2023, 2012–2019) ÷ RivR2O's POC over the same years ====")
@printf("%-12s%10s%10s%9s\n", "river", "RivR2O", "measured", "factor")
for ((name, _, _, measured), I, f) in zip(rivers, cells, factors)
    @printf("%-12s%10.0f%10.0f%9.3f%s\n", name, reference[I] / 1e3, measured, f, name in dammed ? @sprintf("   from %d; %.3f before (%s)", dam_year, pre_dam_factor, pre_dam) : "")
end
@printf("%-12s%10.0f%10.0f%9.3f   (%d cells)\n", "other rivers", sum(reference[others]) / 1e3, pan_arctic_measured - six_rivers_measured, others_factor, count(>(0), reference[others]))
println("(Gg C yr⁻¹)")

"the factor of every cell in a year"
function scaling(year)
    scale = ones(length(lon), length(lat))
    scale[others] .= others_factor
    for ((name, _, _, _), I, f) in zip(rivers, cells, factors)
        scale[I] = name in dammed && year < dam_year ? pre_dam_factor : f
    end
    return scale
end

println("\n==== POC before and after (Tg C yr⁻¹) ====")
@printf("%-6s%14s%14s%14s%14s%10s%10s\n", "year", "pan-Arctic", "after", "north of 60°", "after", "global", "after")
north = [lat[j] > 60 for i in eachindex(lon), j in eachindex(lat)]
for year in (1901, 1949, 1950, 1990, 2015)
    year in years || continue
    before = poc(year); after = before .* scaling(year)
    @printf("%-6d%14.2f%14.2f%14.2f%14.2f%10.1f%10.1f\n", year, sum(before[region]) / 1e6, sum(after[region]) / 1e6, sum(before[north]) / 1e6, sum(after[north]) / 1e6, sum(before) / 1e6, sum(after) / 1e6)
end

if write_files
    mkpath(target)
    for year in years
        cp(joinpath(source, file(year)), joinpath(target, file(year)); force = true)
        NCDataset(joinpath(target, file(year)), "a") do ds
            variable = ds["POC"]
            values = Array(variable)
            scale = scaling(year)
            for I in CartesianIndices(values)
                ismissing(values[I]) || (values[I] = values[I] * scale[I])
            end
            variable[:, :] = values
            ds.attrib["arctic_poc"] = "POC of the pan-Arctic rivers scaled to the measured exports of 2012-2019 (Behnke et al. 2023): the six ArcticGRO rivers each by " *
                                      "measured / RivR2O over those years, the other rivers by one factor ($(round(others_factor, digits = 3))); the Ob and Yenisey by " *
                                      "the $(pre_dam) factor before $(dam_year) (scripts/arctic_river_poc.jl)"
        end
    end
    println("\nwrote $(length(years)) files to $target")
end
