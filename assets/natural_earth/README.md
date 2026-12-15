# Natural Earth map data (public domain)

Land, ocean, coastline and country-border shapefiles at 1:110m and 1:50m from Natural Earth
(https://www.naturalearthdata.com, via https://github.com/nvkelso/natural-earth-vector), in the folder
layout cartopy expects for pre-downloaded data. The report draws its maps from these files, so it needs no
internet access: compute nodes usually have none, and cartopy would otherwise download them while saving
the first map, which fails the REPORT step.

Natural Earth data are in the public domain (terms: https://www.naturalearthdata.com/about/terms-of-use/).
