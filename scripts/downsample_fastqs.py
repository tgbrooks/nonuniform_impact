import argparse
import gzip
import numpy as np

parser = argparse.ArgumentParser("downsample fastqs")
parser.add_argument("input_R1", help="file to read in as .fastq")
parser.add_argument("input_R2", help="file to read in as .fastq")
parser.add_argument("output_R1", help="file to write out as .fastq.gz")
parser.add_argument("output_R2", help="file to write out as .fastq.gz")
parser.add_argument("--desired_read_count", type=int)
parser.add_argument("--starting_read_count", type=int)

args = parser.parse_args()

# Seed deterministically
rng = np.random.default_rng([ord(x) for x in args.input_R1 + args.input_R2])

desired_read_counts = args.desired_read_count
raw_read_counts = args.starting_read_count
assert desired_read_counts <= raw_read_counts
reads_retained_so_far = 0
reads_processed = 0
with (
    open(args.input_R1) as R1_in,
    open(args.input_R2) as R2_in,
    gzip.open(args.output_R1, "wt", compresslevel=6) as R1_out,
    gzip.open(args.output_R2, "wt", compresslevel=6) as R2_out,
):
    while True:
        try:
            this_read1 = [next(R1_in), next(R1_in), next(R1_in), next(R1_in)]
            this_read2 = [next(R2_in), next(R2_in), next(R2_in), next(R2_in)]
        except StopIteration:
            # No more to read
            print(
                f"Ran out of reads:\n{reads_retained_so_far=}\n{desired_read_counts=}\n{raw_read_counts=}\n{reads_processed=}"
            )
            break

        reads_processed += 1
        assert this_read1[0].startswith("@")
        assert this_read2[0].startswith("@")

        if (
            reads_processed == raw_read_counts
            or reads_retained_so_far == desired_read_counts
        ):
            # All done, no more reads needed
            continue

        # coin-flip to see if we retain it
        retention_prob = (desired_read_counts - reads_retained_so_far) / (
            raw_read_counts - reads_processed
        )
        retain = rng.random() < retention_prob
        if retain:
            # output read
            for line in this_read1:
                R1_out.write(line)
            for line in this_read2:
                R2_out.write(line)
            reads_retained_so_far += 1
