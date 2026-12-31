# Send one picture with a caption to Telegram through the public client (credentials stay in the user
# environment and are never printed). Appends a receipt to results/telegram_delivery.log.
# Usage: julia --project=<repo>/third_party/JXfoil tg_photo.jl <png> <caption>
using Dates,SHA
const LAB=@__DIR__
const WS=normpath(joinpath(LAB,"..","..",".."))
include(joinpath(WS,"01_PUBLIC_PROJECT_REPOSITORY","tools","telegram","TelegramClient.jl"))
file=ARGS[1];caption=ARGS[2]
try
    TelegramClient.send_file(TelegramClient.Client(),file,caption;photo=true)
    mkpath(joinpath(LAB,"results"))
    open(joinpath(LAB,"results","telegram_delivery.log"),"a") do io
        println(io,now(UTC)," UTC photo delivered ",basename(file)," SHA256 ",bytes2hex(open(sha256,file)))
    end
    println("Telegram photo delivered")
catch err
    safe=err isa ErrorException&&startswith(err.msg,"Telegram ") ? err.msg : string(nameof(typeof(err)))
    println("Telegram delivery not confirmed: ",safe);exit(2)
end
