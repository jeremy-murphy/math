#  Copyright Jeremy W. Murphy 2026.
#  Distributed under the Boost Software License, Version 1.0.
#  (See accompanying file LICENSE_1_0.txt or copy at https://www.boost.org/LICENSE_1_0.txt)
#
#  Graphs of the polynomial_roots_performance results.
#
#  1. Run the benchmark with JSON output (see polynomial_roots_performance.cpp for building it):
#        polynomial_roots_performance --benchmark_out=results.json --benchmark_out_format=json
#  2. Write the data files, from one or more JSON files (the fastest run of each benchmark is used):
#        python3 polynomial_roots_plot_data.py plots results.json
#  3. Draw doc/graphs/polynomial_roots_benchmark.png, polynomial_roots_literature.png and polynomial_roots_accuracy.png:
#        cd plots && gnuplot ../polynomial_roots_performance.gp

# The machine and build the results come from, for the titles.
machine = "Intel Core i7-1265U at 4.0 GHz, GCC 14 -O3 -march=native, Google Benchmark"

surface = "#fcfcfb"; ink = "#0b0b0b"; ink2 = "#52514e"; muted = "#898781"; grid = "#e1e0d9"; axis = "#c3c2b7"

# Solvers: categorical slots 1-4, each with its own marker as a second channel.
set style line 1 lc rgb "#2a78d6" lw 2 pt 7  ps 1.4   # polynomial_roots: circle
set style line 2 lc rgb "#eb6834" lw 2 pt 5  ps 1.3   # companion matrix: square
set style line 3 lc rgb "#1baf7a" lw 2 pt 9  ps 1.7   # hyper-Catalan, deflation (default): triangle
set style line 4 lc rgb "#eda100" lw 2 pt 13 ps 1.7   # hyper-Catalan, Newton-polygon seeds: diamond

set terminal pngcairo size 1400,1180 enhanced font "Helvetica,15" background rgb surface
set output "polynomial_roots_benchmark.png"
set border 3 lc rgb axis lw 1
set tics nomirror textcolor rgb ink2 scale 0.6
set grid ytics lc rgb grid lw 1 lt 1 dt 1
set key textcolor rgb ink noautotitle samplen 2.5 spacing 1.25 width 1 top left Left reverse
set xlabel textcolor rgb ink2
set ylabel textcolor rgb ink2
set title textcolor rgb ink font ",16"
set datafile missing "NaN"

set multiplot layout 2,2 title "Boost.Math polynomial root finders  ·  ".machine font ",19" textcolor rgb ink \
    margins 0.085,0.985,0.08,0.9 spacing 0.08,0.13

# Time against degree: Kac and z^n - 1, then Chebyshev, in double, then Kac in cpp_bin_float_50. The y label goes on the
# left column, and the one legend where the lines leave room: the top left of the Chebyshev panel, given a decade of
# headroom.
set logscale xy
set format y "10^{%L}"
set xlabel "degree"
do for [f in "kac unity chebyshev"] {
   t = (f eq "kac") ? "Kac (random normal coefficients), double" : \
       (f eq "unity") ? "z^n - 1, double" : "Chebyshev T_n, double"
   set title t
   if (f eq "unity") { unset ylabel } else { set ylabel "time per solve (µs)" }
   if (f eq "chebyshev") {
      set key top left; set xrange [3:85]; set yrange [1:1e6]; set xtics ("4" 4, "16" 16, "64" 64)
   } else {
      unset key; set xrange [3:5500]; set yrange [*:*]
      set xtics ("4" 4, "16" 16, "64" 64, "256" 256, "1024" 1024, "4096" 4096)
   }
   plot "time_double_".f.".dat" using 1:2 with linespoints ls 1 title "polynomial\\_roots", \
        ""                       using 1:3 with linespoints ls 2 title "companion matrix", \
        ""                       using 1:4 with linespoints ls 3 title "hyper-Catalan, deflation (default)", \
        ""                       using 1:5 with linespoints ls 4 title "hyper-Catalan, Newton-polygon seeds"
}

unset key
unset ylabel
set xrange [3:85]
set yrange [*:*]
set xtics ("4" 4, "16" 16, "64" 64)
set title "Kac, cpp\\_bin\\_float\\_50"
plot "time_cpp_bin_float_50_kac.dat" using 1:2 with linespoints ls 1 title "polynomial\\_roots", \
     ""                              using 1:3 with linespoints ls 2 title "companion matrix", \
     ""                              using 1:4 with linespoints ls 3 title "hyper-Catalan, deflation (default)", \
     ""                              using 1:5 with linespoints ls 4 title "hyper-Catalan, Newton-polygon seeds"
unset multiplot

# Time for the polynomials from the literature: a dot plot, as each is one case, in the order of
# polynomial_roots_plot_data.py.
set terminal pngcairo size 1700,700 enhanced font "Helvetica,15" background rgb surface
set output "polynomial_roots_literature.png"
unset logscale x
set logscale y
set format y "10^{%L}"
set xrange [-0.6:9.6]
set yrange [10:1e6]
set xtics ("Mandelbrot\n63" 0, "Mandelbrot\n255" 1, "truncated\nexp. 100" 2, "Laguerre\nL_{40}" 3, "Mignotte\n20" 4, \
           "Kameny\nc = 1000" 5, "Zeng\n50" 6, "Zeng\n44" 7, "reverse\nWilkinson 20" 8, "2^j - 3\n20" 9) \
          textcolor rgb ink2
set xlabel ""
set ylabel "time per solve (µs)"
set key top right
set title "Polynomials from the literature, double: time per solve  ·  ".machine font ",17"
set lmargin at screen 0.07
set rmargin at screen 0.985
set bmargin at screen 0.16
set tmargin at screen 0.88
plot "time_literature.dat" using ($0-0.27):2 with points ls 1 title "polynomial\\_roots", \
     ""                    using ($0-0.09):3 with points ls 2 title "companion matrix", \
     ""                    using ($0+0.09):4 with points ls 3 title "hyper-Catalan, deflation (default)", \
     ""                    using ($0+0.27):5 with points ls 4 title "hyper-Catalan, Newton-polygon seeds"
unset lmargin
unset rmargin
unset bmargin
unset tmargin
set title font ",16"

# Accuracy: a dot plot (log axes, so no bars), two measures in two panels, one above the other. The cases are those of
# polynomial_roots_plot_data.py, in its order: the benchmark's families, then, right of the dashed line, the polynomials
# from the literature.
set terminal pngcairo size 2300,1250 enhanced font "Helvetica,15" background rgb surface
set output "polynomial_roots_accuracy.png"
unset logscale x
set logscale y
set xrange [-0.6:16.6]
set yrange [*:*]
set xtics ("Kac\n64" 0, "Kac\n1024" 1, "z^n - 1\n1024" 2, "Chebyshev\nT_{16}" 3, "Chebyshev\nT_{64}" 4, \
           "Wilkinson\n15" 5, "graded\n10^{-k}, k ≤ 12" 6, "Mandelbrot\n63" 7, "Mandelbrot\n255" 8, \
           "truncated\nexp. 100" 9, "Laguerre\nL_{40}" 10, "Mignotte\n20" 11, "Kameny\nc = 1000" 12, "Zeng\n50" 13, \
           "Zeng\n44" 14, "reverse\nWilkinson 20" 15, "2^j - 3\n20" 16) \
          textcolor rgb ink2
set grid ytics
set format y "10^{%L}"
set xlabel ""
set arrow 1 from 6.5, graph 0 to 6.5, graph 1 nohead lc rgb axis dt 2 lw 1.5
set multiplot layout 2,1 title "Accuracy of each root (double): worst root per polynomial" font ",19" \
    textcolor rgb ink margins 0.06,0.99,0.08,0.91 spacing 0.08,0.12
set yrange [1e-2:1e17]
set title "Backward error, coefficientwise (ulps)"
set ylabel "|p(z)| ÷ Σ|a_i||z|^i ÷ ε"
set key top left
plot "accuracy_bwd.dat" using ($0-0.18):2 with points ls 1 title "polynomial\\_roots", \
     ""                 using ($0):3 with points ls 2 title "companion matrix", \
     ""                 using ($0+0.18):4 with points ls 3 title "hyper-Catalan (default)"
set yrange [1e-17:10]
set title "Forward error, relative to the 100-digit roots"
set ylabel "|z - z_{ref}| ÷ |z_{ref}|"
unset key
plot "accuracy_fwd.dat" using ($0-0.18):2 with points ls 1 title "polynomial\\_roots", \
     ""                 using ($0):3 with points ls 2 title "companion matrix", \
     ""                 using ($0+0.18):4 with points ls 3 title "hyper-Catalan (default)"
unset multiplot
