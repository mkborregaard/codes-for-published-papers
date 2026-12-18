using CSV, SpatialEcology, StatsPlots, DataFrames
cd("/Users/michael/Dropbox/Mountain project/New Polygons/Species grid distributions")
bd = CSV.read("birds_PA_matrix.csv")
am = CSV.read("amphibians_PA_matrix.csv")
ma = CSV.read("mammals_PA_matrix.csv")

getname(Long, Lat) = string.(Long, "_", Lat)
getname(asm::Assemblage) = (cd = coordinates(asm); getname(cd[:,1], cd[:,2]))
getcd(data) = DataFrame(site = getname(data.Long, data.Lat), Long = data.Long, Lat = data.Lat)
bird = Assemblage(bd[4:end], getcd(bd), sitecolumns = false)
amph = Assemblage(am[4:end], getcd(am), sitecolumns = false)
mamm = Assemblage(ma[4:end], getcd(ma), sitecolumns = false)

addsitestats!(bird, DataFrame(site = sitenames(bird), bird_richness = richness(bird)), :site)
addsitestats!(bird, DataFrame(site = getname(amph), amph_richness = richness(amph)), :site)
addsitestats!(bird, DataFrame(site = getname(mamm), mamm_richness = richness(mamm)), :site)
addsitestats!(bird, bird[:mamm_richness] .+ bird[:amph_richness] .+ bird[:bird_richness], :total_richness)

bdrich = DataFrame(site = getname(bird), birdrich = richness(bird))
bdrich = join(bdrich, DataFrame(site = getname(amph), amphrich = richness(amph)), kind = :left, on = :site)
bdrich = join(bdrich, DataFrame(site = getname(mamm), mammrich = richness(mamm)), kind = :left, on = :site)
bdrich[:Long] = coordinates(bird)[:,1]
bdrich[:Lat] = coordinates(bird)[:,2]
bdrich.birdrich .= replace(bdrich.birdrich, missing => 0)
bdrich.amphrich .= replace(bdrich.amphrich, missing => 0)
bdrich.mammrich .= replace(bdrich.mammrich, missing => 0)
bdrich[:total_richness] = bdrich.amphrich .+ bdrich.mammrich .+ bdrich.birdrich


plot(birds, c = :Spectral_r)

tempprec = CSV.read("../Climatic data/TempPrec.txt",delim = '\t', allowmissing = :auto)
tp = hcat(getcd(tempprec) , tempprec[:,3:4])
bdrich = join(bdrich, tp[:,[1,4,5]], kind = :left, on = :site)

npp = CSV.read("../Climatic data/NPP/NPP.txt",delim = '\t', allowmissing = :auto)
[npp[x] .= round.(npp[x], digits = 1) for x in (:Long, :Lat)]
np = hcat(getcd(npp), npp[:,3:3])
bdrich = join(bdrich, np[:, [1,4]], kind = :left, on = :site)

wal = CSV.read("../Climatic data/Wallace_regions.txt", delim = '\t', allowmissing = :auto)
wal = wal[:, [:coord, :Region, :Realm]]
rename!(wal, :coord => :site)
bdrich = join(bdrich, wal, kind = :left, on = :site)

bdrich = CSV.read("richness.txt")

#--------------------
# Analyses
using StatsPlots
default(ms = 1, alpha = 0.6, smooth = true, msc = :white, msw = 0.1)
@df bdrich scatter(:NPP, :total_richness, group = :Realm)
@df bdrich scatter(:MeanTemp, :total_richness, group = :Realm)
@df bdrich scatter(:AnnPrec, :total_richness, group = :Realm)
@df bdrich scatter(:AnnPrec, :MeanTemp, :total_richness, group = :Realm)
@df bdrich scatter(:Long, :Lat, group = :Realm)

using GLM, StatsModels
mod = lm(@formula(total_richness ~ MeanTemp + AnnPrec + Realm), bdrich)
bdrich.res = Vector{Union{Float64, Missing}}(missing, nrow(bdrich))
bdrich.pred = similar(bdrich.res)
cc = mod.mf.nonmissing
bdrich.res[cc] .= residuals(mod)
bdrich.pred[cc] .= predict(mod)

CSV.write("richness.txt", bdrich)

using BSON
bson("mod", Dict("mod"=>mod))

@df bdrich scatter(:Long, :Lat, marker_z = :res,
    c = :RdBu_r, label = "", clims = (-766, 766),
    alpha = 1, ms = 0.05, msc = :transparent,
    aspect_ratio = 1)


# ----------------------------
# Final map
using CSV, SpatialEcology, StatsPlots, DataFrames
cd("/Users/michael/Dropbox/Mountain project/New Polygons/Species grid distributions")
bd = CSV.read("birds_PA_matrix.csv")
getname(Long, Lat) = string.(Long, "_", Lat)
getname(asm::Assemblage) = (cd = coordinates(asm); getname(cd[:,1], cd[:,2]))
getcd(data) = DataFrame(site = getname(data.Long, data.Lat), Long = data.Long, Lat = data.Lat)
bird = Assemblage(bd[4:end], getcd(bd), sitecolumns = false)
bdrich = CSV.read("richness.txt")
addsitestats!(bird, bdrich, :site)
plot(bird[:total_richness] .- bird[:pred], bird, c = :balance, clim = (-780, 780), framestyle = :none, legend = false)

using Shapefile
cst = open("/Users/michael/Dropbox/Mountain project/New Polygons/Mountain polygons/coastplot.shp", "r") do IO
    read(IO, Shapefile.Handle)
end
plot!(cst.shapes, linewidth = 0.3, fillalpha = 0)
