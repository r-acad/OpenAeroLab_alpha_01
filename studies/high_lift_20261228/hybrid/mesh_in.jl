# mesh_in.jl: a mesh of case_*.jl (blocks of ElementBlock, free cells) as the solver's HybridBlocks
read_mesh(f)=(g=deserialize(f);c=[P.hybrid_cblock(b.X,b.Y,b.nw,b.Xs,b.Ys;label="element $k") for (k,b) in enumerate(g.blocks)];nb=sum(length(b.X)+length(b.Xs) for b in g.blocks);P.HybridBlocks(first(splitext(basename(f))),c,g.xn[nb+1:end],g.yn[nb+1:end],g.c,g.far))
