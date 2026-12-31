# rep(file, old=>new...): exact replacements, each old text once; the file's own line endings are kept.
function rep(p,ps...)
    raw=read(p,String);crlf=occursin("\r\n",raw);s=replace(raw,"\r\n"=>"\n")
    for (a,b) in ps;n=length(findall(a,s));n==1 || error("$p: $n matches of $(first(a,70))");s=replace(s,a=>b);end
    write(p,crlf ? replace(s,"\n"=>"\r\n") : s)
end
