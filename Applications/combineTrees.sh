module load openjdk/17

files=*_rep0.trees

for f in $files
do
    base=${f/_rep0.trees/}

    # 1. combine the three replicates
    # -b 10 -resample 20000 reproduces the 13503-tree files in trees_long/
    job_output=$(qsub -cwd -l h_rt=12:00:00 -l mem_free=16G -pe smp 1 -N comb -j y -o ${base}_combine.out -b y \
        ~/beast/bin/logcombiner \
        -log ${base}_rep0.trees \
        -log ${base}_rep1.trees \
        -log ${base}_rep2.trees \
        -o ${base}_combined.trees \
        -b 10 -resample 20000)

    echo "Submitted combine $base: $job_output"
    job_id=$(echo $job_output | awk '{print $3}')

    # 2. replay the combined file through CladeLogger via feast's LogFileIterator
    cat > ${base}_clades.xml <<EOF
<beast version="2.7" namespace="beast.base.inference:beast.base.evolution.tree">
    <run spec="feast.fileio.logfileiterator.LogFileIterator">
        <logFileState spec="feast.fileio.logfileiterator.TreeLogFileState"
                      logFileName="${base}_combined.trees">
            <tree spec="Tree" id="tree"/>
        </logFileState>

        <logger spec="Logger" logEvery="1" fileName="${base}_clades.txt">
            <log spec="targetedbeast.logger.CladeLogger" tree="@tree"/>
        </logger>
    </run>
</beast>
EOF

    job_output=$(qsub -cwd -l h_rt=12:00:00 -l mem_free=16G -pe smp 1 -hold_jid $job_id -N clades -j y -o ${base}_clades.out \
        ~/beast/bin/beast -overwrite -seed 1 ${base}_clades.xml)

    echo "Submitted clades  $base: $job_output"
done
