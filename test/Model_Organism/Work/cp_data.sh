cd /data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work

species=(Arabidopsis_thaliana Danio_rerio Drosophila_melanogaster Oryza_sativa Zea_mays)
sources=(1_Public 2_HiTE 3_EDTA 4_RM2)

for sp in "${species[@]}"; do
  for src in "${sources[@]}"; do
    name=${src#*_}
    dest="1_TE_lib/${src}/${sp}"
    mkdir -p "$dest"

    libdir="../${sp}/TE_lib/${name}"
    if compgen -G "${libdir}/*.fa" >/dev/null; then
      cp -v "${libdir}"/*.fa "$dest"/
    else
      echo "[WARN] no TE lib: ${libdir}/*.fa"
    fi

    out="../${sp}/RM/${src}_RM/result/${sp}.fa.out"
    if [ -f "$out" ]; then
      cp -v "$out" "$dest"/
    else
      echo "[WARN] no .out : $out"
    fi
  done
done
