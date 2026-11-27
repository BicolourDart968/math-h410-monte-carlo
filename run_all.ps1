$rayons = "0", "3.5", "6", "8.5", "15"   # en texte, pour éviter "3,5" en locale française
$n = 10
$sortie = "resultats.csv"
$inv = [Globalization.CultureInfo]::InvariantCulture

# les anciens fichiers sont renommés, pas écrasés (le programme ajoute à la fin)
$date = Get-Date -Format "yyyyMMdd_HHmmss"
foreach ($f in $sortie, "profils_fe.csv", "spectre_cible.csv") {
    if (Test-Path $f) { Rename-Item $f ("{0}_{1}.csv" -f [IO.Path]::GetFileNameWithoutExtension($f), $date) }
}

# t : temps de calcul mesuré par le programme ; t_total : durée complète de l'exécution
"mode,r,z,eps_z,C,eps_C,n_th,n_epi,n_rap,t,graine,t_total" | Set-Content $sortie

$chrono_global = [Diagnostics.Stopwatch]::StartNew()

function Lancer($r, $mode) {
    $sw = [Diagnostics.Stopwatch]::StartNew()
    if ($mode -eq "a") { $l = & .\mc.exe $r a | Select-String '^CSV,' }
    else               { $l = & .\mc.exe $r   | Select-String '^CSV,' }
    $sw.Stop()
    $tt = $sw.Elapsed.TotalSeconds.ToString("F3", $inv)
    $l.Line.Substring(4) + "," + $tt | Add-Content $sortie
    return $tt
}

# splitting : les 5 cas
foreach ($r in $rayons) {
    for ($i = 1; $i -le $n; $i++) {
        $tt = Lancer $r ""
        Write-Host "split  r = $r  run $i/$n  ($tt s)"
    }
}

# analogue : sans sphère et r = 15, pour la FOM
foreach ($r in "0", "15") {
    for ($i = 1; $i -le $n; $i++) {
        $tt = Lancer $r "a"
        Write-Host "analogue  r = $r  run $i/$n  ($tt s)"
    }
}

$chrono_global.Stop()
$total = $chrono_global.Elapsed.TotalSeconds.ToString("F1", $inv)
Write-Host "Durée totale : $total s"
"$date,$total" | Add-Content "temps_run_all.csv"
