set -e

options=("MAX")
# options2=("ASS" "ASS2" "ASSMIN" "ASSDMAX" "CSEQ" "ONECMAX")
# options=("ASS" "ASS2" "ASSMIN" "ASSDMAX" "CSEQ" "ONECMAX" "ONECDMAX" "GCSEQ" "ONEGCMAX" "ONEGCDMAX")

fracs=("0.05" 0.1 0.2 0.3 0.4 0.5 0.6 0.7)
skips=(-1 2 10 100 1000)
# file="instance/MyTests/RAND1/50_0.30.txt"
for i in 3; do
  for file in "instance/MyTests/RAND${i}"/*; do
    for opt in "${options[@]}"; do
      julia harmonic.jl $file "outGreedy/${opt}_${i}" $opt -m 12 -c 1 -s greedy -v 50
      julia harmonic.jl $file "outCut1Local/${opt}_${i}" $opt -m 12 -c 1 -v 50
      # julia harmonic.jl $file "outCut3/${opt}_${i}" $opt -m 12 -c 3
      # julia harmonic.jl $file "checkcut1/${i}_${opt}_gr" $opt -m 6.5 -t 3600 -c 1 -s greedy
    #   julia harmonic.jl "$file" "outCut2/${opt}_${i}.txt" "$opt" 0 0
    # for opt in "${options[@]}"; do
    #   for skip in "${skips[@]}"; do
    #     for frac in "${fracs[@]}"; do
    #       julia harmonic.jl "$file" "outMultiParameters/${opt}_${i}_c1_sk${skip}_fr${frac}_stop_greedy_.txt" $opt -c 1 -s greedy -S $skip -f $frac -t 3600 -m 15 
    #       # julia harmonicCut.jl "$file" "relCut1/${opt}_${i}.txt" "$opt" 0 0 cut1
    #     done
    #   done
    done
  done
done

# for i in 2 3~~~~~~´
# do
#   for file in "instance/MyTests/RAND${i}"/*; do
#     julia harmonic.jl $file fds2min ASS -m 8 -t 2700 -v 30
#     # for opt in "${options[@]}"; do
#     #   julia harmonic.jl "$file" "outCut1/${opt}_${i}.txt" "$opt" 0 0 cut1
#     #   julia harmonic.jl "$file" "outCut2/${opt}_${i}.txt" "$opt" 0 0
#     # done
#     # for opt in "${options[@]}"; do
#     # for frac in "${fracs[@]}"; do
#     #   for skip in "${skips[@]}"; do
#     #     julia harmonic.jl "$file" "outMultiParameters/${opt}_${i}_0_1_${skip}_${frac}_1_.txt" ASS 0 1 "$skip" "$frac" 1
#     #   # julia harmonicCut.jl "$file" "relCut1/${opt}_${i}.txt" "$opt" 0 0 cut1
#     #   done
#     # done
#   done
# done
