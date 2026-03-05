import sys
import collections
# BEERS output misses some values that are necessary for downstream use
# here we recompute those from the paired ends

firstreads = dict()
secondreads = dict()
corrected_firstreads = dict()
corrected_secondreads = dict()
qname_queue = collections.deque()
for line in sys.stdin:
    if line.startswith("@"):
        print(line.strip())
        continue

    qname, *fields = line.strip().split("\t")

    flag, rname, pos, mapq, cigar, rnext, pnext, tlen, seq, qual = fields

    if qname in firstreads:
        # we now have the second read of a pair
        # and can correct both
        fields1 = firstreads.pop(qname)
        flag1, rname1, pos1, mapq1, cigar1, rnext1, pnext1, tlen1, seq1, qual1 = fields1
        corrected_secondreads[qname] = (
            flag,
            rname,
            pos,
            mapq,
            cigar,
            rname1,  # firstread's rname
            pos1,  # firstread's pos
            tlen,
            seq,
            qual,
        )
        corrected_firstreads[qname] = (
            flag1,
            rname1,
            pos1,
            mapq1,
            cigar1,
            rname,  # secondread's rname
            pos,  # secondread's pos
            tlen1,
            seq1,
            qual1,
        )
        qname_queue.append((qname, 2))
    else:
        # We are the first read of a pair
        # have to store it for later
        firstreads[qname] = fields
        qname_queue.append((qname, 1))

    # Actually output the values
    # make sure to output them in the same order they were read in from
    # using qname_queue to synchronize that
    # NOTE: may have many complete pairs in between the first and second reads of a pair
    # which means we need to thread this carefully to not drop reads.
    while len(qname_queue) > 0:
        active_qname, readnum = qname_queue[0]
        if readnum == 1:
            if active_qname in corrected_firstreads:
                fields = corrected_firstreads.pop(active_qname)
                qname_queue.popleft()
            else:
                break
        elif readnum == 2:
            if active_qname in corrected_secondreads:
                fields = corrected_secondreads.pop(active_qname)
                qname_queue.popleft()
            else:
                break

        print("\t".join((active_qname, *fields)))

assert len(corrected_secondreads) == 0
assert len(corrected_firstreads) == 0
assert len(qname_queue) == 0
