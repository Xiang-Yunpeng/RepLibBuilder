#!/bin/bash
# Verify that the required Dfam partitions are in place before running RLB
#
# When a partition is missing, famdb does not raise an error; it silently returns
# fewer entries, RLB still runs to completion with exit code 0, and the result is
# a fake five-source library.
# The criterion is that the lineage-specific entry count is far above 0.
# Do not read the "found in partitions" field, it proved unreliable in practice
# (rice partition 6 was demonstrably in place and yielded 1905 entries, yet that
# field still reported partitions: 0)
#
# Activate the environment before running:
#   source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh && conda activate repeat

FAMDB="/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/modules/famdb/famdb.py"
DFAM="/data02/xiangyunpeng/Database/Dfam"

echo "--- Partitions in place ---"
python "$FAMDB" -i "$DFAM" info | grep "^ Partition"

echo
echo "--- Lineage-specific entry count per species ---"
echo "    Format: N entries in ancestors; M lineage-specific entries"
echo "    A pass requires M far above 0; M=0 means the partition is missing or the species has no entry in Dfam"
echo
for x in "Arabidopsis 3702 5" "Rice 4530 6" "Corn 4577 6" "Fruitfly 7227 1" "Zebrafish 7955 4"; do
    set -- $x
    printf "%-12s taxid %-6s expected partition %-2s : " "$1" "$2" "$3"
    python "$FAMDB" -i "$DFAM" lineage -ad -f totals "$2"
done
