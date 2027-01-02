# candidates.jl : meshes with other cell heights (regrow.jl) and their cell counts along the wall, along each wake and across before the rows are placed anew (PLAN.md)
const GROW=Dict(
    "g8"=>(wall=1.12,zones=((1e-4,1.08),(.15,1.16))),                 # the first idea: fine near the section, coarse from 0.15 chord on. Worse than Fine (read 1 January 2027)
    "o8"=>(wall=1.12,zones=((.15,1.08),)),                            # the opposite: fine from 0.15 chord on
    "b7"=>(wall=1.12,zones=((.05,1.07),(3.,1.2))),                    # fine from 0.05 to 3 chords
    "b7w"=>(wall=1.12,zones=((.05,1.07),(10.,1.2))),                  # fine from 0.05 to 10 chords
    "b7s"=>(wall=1.12,zones=((.05,1.07),(10.,1.2))))                  # the same rows, fewer cells along the wall and the wake
merge!(LEVELS,Dict(k=>(k=="b7s" ? (512,104,142) : (640,128,142)) for k in keys(GROW)))
