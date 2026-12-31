# patch.jl <repo> <edits.txt>: "@@@ file", then blocks "<<<" old "===" new ">>>"; every old text must occur once; CRLF kept; nothing is written unless all fit
function main()
    d=joinpath(ARGS[1],"solvers","pbcav_s1030");F=Dict{String,String}();f="";mode=0;old=String[];new=String[];bad=0
    for l in split(replace(read(ARGS[2],String),"\r\n"=>"\n"),'\n')
        if startswith(l,"@@@ ");f=joinpath(d,l[5:end]);haskey(F,f) || (F[f]=replace(read(f,String),"\r\n"=>"\n"))
        elseif l=="<<<";mode=1;empty!(old);empty!(new)
        elseif l=="===" && mode==1;mode=2
        elseif l==">>>";a=join(old,"\n");b=join(new,"\n");n=count(a,F[f]);n==1 ? (F[f]=replace(F[f],a=>b)) : (bad+=1;println("found $n times: ",first(a,160)));mode=0
        elseif mode==1;push!(old,l);elseif mode==2;push!(new,l);end
    end
    bad==0 || error("$bad edits do not fit: nothing written");for (f,s) in F;write(f,replace(s,"\n"=>"\r\n"));println("written ",f);end
end;main()
