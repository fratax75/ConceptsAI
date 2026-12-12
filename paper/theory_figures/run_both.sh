cd /home/claude/build/theory_figures
[ -f cc.done ] || (rm -f complexity_curves_results.txt; for n in 1 2 3 4; do python3 make_complexity_curves.py $n >> cc.log 2>&1; done && touch cc.done)
[ -f both500_f.done ] || (python3 make_frame_both_test.py 500 0 smooth_mstep_ladder_fine >> both500_f.log 2>&1 && touch both500_f.done)
