
using RCall, Plots, DataFrames, QHull
#pyplot()

R"""
library(raster)
temperature <- raster("Climatic Data/10MinuteTempPrec/bio1.bil")
precipitation <- raster("Climatic Data/10MinuteTempPrec/bio12.bil")
load("Climatic Data/TempPrec.RData")
""";

prec = rcopy(R"lapply(precmount$zoomed, getValues)")
temp = rcopy(R"lapply(tempmount$zoomed, getValues)") ./ 10
names = rcopy(R"names(precmount$meanvar)")
tpall = rcopy(R"getValues(temperature)") ./ 10
prall = rcopy(R"getValues(precipitation)")
allkeeps = .!(ismissing.(tpall .+ prall))
tpall = tpall[allkeeps]
prall = prall[allkeeps];

R"""
library(nodiv)
library(Cairo)
Cairo("prec.pdf",type = "pdf", width = 12, height = 5, units = "in")
plot(log(precipitation), col = rev(nodiv:::custom_palette("HMrainbow", 64)))
dev.off()
"""

R"""
load("inouttempprec.RData")
"""
tempinmounts = rcopy("getValues(inmt)") ./ 10
tempinlow = rcopy("getValues(outmt)") ./ 10
precinmounts = rcopy("getValues(inmpr)")
precinlow = rcopy("getValues(outmpr)")
lowkeeps = !isna(tempinlow .+ precinlow)
tempinlow = tempinlow[lowkeeps]
precinlow = precinlow[lowkeeps]
mountkeeps = !isna(tempinmounts .+ precinmounts)
tempinmounts = tempinmounts[mountkeeps]
precinmounts = precinmounts[mountkeeps];

R"""
library(raster)
library(rgdal)
load("Mountain polygons/plotting_polygons.RData")
ama <- readOGR("Climatic Data","Amazonia2")
temp <- raster("Climatic data/10MinuteTempPrec/bio1.bil")
tempama <- crop(temp, extent(ama))
tempama <- mask(tempama, ama)
tempama <- mast(tempama, mountplot, inverse = T)
prec <- raster("Climatic data/10MinuteTempPrec/bio12.bil")
precama <- crop(prec, extent(ama))
precama <- mask(precama, ama)
precama <- mask(precama, mountplot, inverse = T)
"""
precama = rcopy(R"getValues(precama)")
tempama = rcopy(R"getValues(tempama)")
tempama = collect(tempama[!isna.(precama)])./10
precama = collect(precama[!isna.(precama)])

using JLD2
@save "climate_mountains.jld" allkeeps lowkeeps mountkeeps names prall prec precinlow precinmounts temp tempinlow tempinmounts tpall precama tempama

#####################

using RCall, Plots, DataFrames, QHull, JLD2
@load "climate_mountains.jld"

counts = [sum(!isna(x)) for x in prec]
histogram(counts, xlab = "Size of mountain region (in grid cells)", legend = false)

find(x->x==maximum(counts), counts)

scatter(tempinlow, precinlow, markersize = 0.4,
markerstrokewidth = 0, legend = false, color = :blue, xlab = "Mean annual temperature", ylab = "Annual precipitation")
scatter!(tempinmounts, precinmounts, markersize = 0.4,
markerstrokewidth = 0, legend = false, color = :red)

histogram(prall, lab = "Precipitation")

logkeep = !(prall .== 0)
histogram(log10(prall[logkeep]), lab = "log10 Precipitation")

scatter(tempinlow, precinlow, markersize = 0.5,
markerstrokewidth = 0, legend = false, color = :blue, yscale = :log10,
ylim = [5, 10000], xlab = "Mean annual temperature", ylab = "Annual precipitation")
scatter!(tempinmounts, precinmounts, markersize = 0.5,
markerstrokewidth = 0, legend = false, color = :red)


#get the cerrado in
using RCall
R"""
library(rgdal)
library(raster)
load("Mountain polygons/plotting_polygons.RData")
temp <- raster("Climatic data/10MinuteTempPrec/bio1.bil")
prec <- raster("Climatic data/10MinuteTempPrec/bio12.bil")
cerr <- readOGR("Climatic Data","Export_Output_5")
cerr <- cerr[7,]
tpc <- mask(temp, cerr)
tpc <- mask(tpc, mountplot, inverse = T)
tpc <- crop(tpc, extent(-62, -41, -26, 0))
prc <- mask(prec, cerr)
prc <- mask(prc, mountplot, inverse = T)
prc <- crop(prc, extent(-62, -41, -26, 0))

"""
tempcerr = skipmissing(rcopy(R"getValues(tpc)"))./10
preccerr = skipmissing(rcopy(R"getValues(prc)"))

prec99 = skipmissing(prec[99])
temp99 = skipmissing(temp[99]);
Rocky = chull(hcat(temp99, prec99))

prec86 = skipmissing(prec[86])
temp86 = skipmissing(temp[86]);

@recipe function f{T<:Chull}(val::T)
    size(val.points, 2) > 2 && warning("Only the two first dimensions are plotted!")
    x = val.points[val.vertices,:]
    seriestype --> :shape
    legend --> false
    x[:,1], x[:,2]
end

 scatter(tpall, prall, ms = 1.5, msw = 0, c = :black, markeralpha = 0.2, legend = false, grid = false)
 xl = xlims()
 yl = ylims()
 # and so on for the other regions
 scatter(tempama, precama, ms = 3, msw = 0, c = :red, grid = false, legend = false, xlim = xl, ylim = yl)
 savefig("Amazon1.pdf")


gr(grid = false, ms = 3, msw = 0, msc = :white, lw = 0, alpha = 0.5, legend = true)

NorthernAndes = chull(hcat(temp86, prec86))
plot(NorthernAndes)
#scatter!(temp86, prec86)

#WestCentAndes = chull(hcat(dropna(temp[131]), dropna(prec[131])))
#plot!(WestCentAndes)

AndYoung = chull(hcat(dropna(temp[41]), dropna(prec[41])))
plot!(AndYoung)

Cerr = chull(hcat(tempcerr, preccerr))
plot!(Cerr)

Amazon = chull(hcat(tempama, precama))
plot!(Amazon) #The amazon
#scatter!(tempama, precama)


hulls = map(1:length(temp)) do i
    keeps = trues(length(prec[i]))
    keeps[isna(prec[i] .+ temp[i])] = false
    pr = Vector{Float64}(prec[i][keeps])
    tp = Vector{Float64}(temp[i][keeps])
    rr = chull(hcat(tp, pr))
    x = rr.points[rr.vertices,:]
    Shape(x[:,1], x[:,2])
end;

plot(hulls', st = :shape, legend = false, linewidth = 0, fillalpha = 0.4)

bigs = find(x -> x>2000, counts)
smalls = find(x -> x<200, counts);

plot(hulls[bigs]', st = :shape, legend = :topleft, lab = names[bigs]', linewidth = 0, fillalpha = 0.4)

plot(hulls[smalls]', st = :shape, legend = false,
lab = names[smalls]', linewidth = 0, fillalpha = 0.5,
xlim = [-25, 30], ylim = [0,5000])

plot(tpall, prall, markersize = 0.6,markerstrokewidth = 0, color = :black,
xlab = "Mean annual temperature", ylab = "Annual precipitation", st = :scatter, legend = false)
plot!(hulls', st = :shape, linewidth = 0, fillalpha = 0.4)

plot(tpall, prall, markersize = 0.6,markerstrokewidth = 0, color = :black, st = :scatter, legend = false)
plot!(hulls[bigs]', st = :shape, legend = :topleft, lab = names[bigs]', linewidth = 0, fillalpha = 0.4)

plot(tpall, prall, markersize = 0.6,markerstrokewidth = 0, color = :black, st = :scatter, legend = false)
plot!(hulls[smalls]', st = :shape, legend = false, linewidth = 0, fillalpha = 0.4)

loghulls = map(1:length(temp)) do i
    keeps = prec[i] .> 1
    keeps[isna(prec[i] .+ temp[i])] = false
    pr = Vector{Float64}(log10(prec[i][keeps]))
    tp = Vector{Float64}(temp[i][keeps])
    rr = chull(hcat(tp, pr))
    x = rr.points[rr.vertices,:]
    Shape(x[:,1], x[:,2])
end;

logkeep = prall .> 1
plot(tpall[logkeep], log10(prall[logkeep]), markersize = 0.6,markerstrokewidth = 0, color = :black,  st = :scatter, legend = false, ylim = [0,4])
plot!(loghulls', st = :shape, legend = false, lab = names[bigs]', linewidth = 0, fillalpha = 0.4)

plot(tpall[logkeep], log10(prall[logkeep]),markersize = 0.6, markerstrokewidth = 0, color = :black, st = :scatter, legend = false, ylim = [0,4])
plot!(loghulls[bigs]', st = :shape, linewidth = 0, fillalpha = 0.4)

plot(tpall[logkeep], log10(prall[logkeep]), markersize = 0.6, markerstrokewidth = 0, color = :black,  st = :scatter, legend = false, ylim = [0,4])
plot!(loghulls[smalls]', st = :shape, legend = false, linewidth = 0, fillalpha = 0.4)



bb = 2 + 3

prall



cmnt = rcopy("coordinates(inmt)")[mountkeeps,:]
(maximum(cmnt[:,1]) - minimum(cmnt[:,1])) / 1e5

xf = floor(Int,cmnt ./ 2e5)
kk = mapslices(x -> "$(x[1])_$(x[2])", xf, 2)
length(unique(kk))

precinmounts = Vector{Float64}(precinmounts)
tempinmounts = Vector{Float64}(tempinmounts)
gridhulls = map(unique(kk)) do i
    tp = tempinmounts[find(kk .== i)]
    pr = precinmounts[find(kk .== i)]
    xk = [0. 0.]
    try
        rr = chull(hcat(tp, pr))
        xk = rr.points[rr.vertices,:]
    catch
    end
    Shape(xk[:,1], xk[:,2])
end;

plot(gridhulls', legend = false, linewidth = 0.4)

sizes = map(gridhulls) do i
    (maximum(i.x) - minimum(i.x)) * (maximum(i.x) - minimum(i.x))
end

histogram(sizes)

plot(gridhulls[sizes .> 400]', legend = false, linewidth = 0.3)

plot()

clow = rcopy("coordinates(outmt)")[lowkeeps,:]
lowcds = floor(Int,clow ./ 2e5)
lowcells = mapslices(x -> "$(x[1])_$(x[2])", lowcds, 2)
length(unique(lowcells))

precinlow = Vector{Float64}(precinlow)
tempinlow = Vector{Float64}(tempinlow)
gridlows = map(unique(lowcells)) do kr
    tp = tempinlow[find(lowcells .== kr)]
    pr = precinlow[find(lowcells .== kr)]
    xk = [0. 0.]
    try
        rr = chull(hcat(tp, pr))
        xk = rr.points[rr.vertices,:]
    catch
    end
    Shape(xk[:,1], xk[:,2])
end;

lowsizes = map(gridlows) do i
    (maximum(i.x) - minimum(i.x)) * (maximum(i.x) - minimum(i.x))
end
histogram(lowsizes)

plot(gridlows[lowsizes .> 200]', legend = false, linewidth = 0.3)

find(x->x == maximum(lowsizes), lowsizes)

unique(lowcells)[602]

[74 75 32 33].*2

nin = find(lowcells .== "74_32")

scatter(precinlow[nin], tempinlow[nin])

clow[nin,:] ./ 4e5

R"""
plot(outmt, ylim = c(0,20)*2e5, xlim = c(30,50)*2e5)
rect(37*2e5, 16*2e5, 38*2e5, 17*2e5)
"""

R"""
plot(inmt, xlim = c(9,10)*4e5, ylim = c(19,20)*4e5)
rect(19*4e5, 9*4e5, 20*4e5, 10*4e5)
"""

unique(lowcells)
