set terminal pngcairo size 1200,600
set size ratio -1
set cbrange [0:0.16]
set xrange[1:400]
set yrange[1:200]
unset tics

do for [s=10100:20000:100] {
    infile  = sprintf('frames/velocity_%05d.dat', s)
    outfile = sprintf('frames/img_%03d.png', (s-10100)/100)
    set output outfile
    plot infile using 1:2:(sqrt($3**2+$4**2)) with image notitle
}