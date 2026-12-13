#!/usr/bin/env bash
# patch_edta_blastrs.sh: make EDTA search with one batched blast-rs blastn call per site.
#
#   patch_edta_blastrs.sh [--edta DIR] [--no-test]   apply (idempotent)
#   patch_edta_blastrs.sh --revert [--edta DIR]      undo
#   patch_edta_blastrs.sh --status [--edta DIR]
#
#   --edta DIR   the directory holding EDTA.pl, EDTA_raw.pl and bin/. Default: found from
#                EDTA.pl on PATH (bioconda's bin/EDTA.pl is a wrapper; the scripts are
#                in $PREFIX/share/EDTA)
#
# WHY. EDTA works around NCBI blastn's poor scaling: flanking_filter.pl pools its queries
# into small chunks, each a single-threaded blastn under a KILL timeout, and TE_purifier.pl
# and cleanup_nested.pl start one blastn process per sequence. blast-rs's blastn gives the
# same hits for a whole query set in one threaded call, so with it these loops are only cost.
#
# WHAT IT CHANGES (exact, anchored edits; a file whose anchors are not found is left alone,
# and nothing is changed at all). Each patched script asks `${blastplus}blastn -version`
# once; only if that names blast_rs does it take the batched path, so with NCBI's blastn the
# scripts run exactly as before. EDTA_BLASTRS_BATCH=0 in the environment also keeps the
# original path.
#   bin/flanking_filter.pl (EDTA_raw.pl, TIR and Helitron)
#     - each stage (end5/end3, then flank) is one chunk: one blastn over every query, with
#       -num_threads <threads> and no per-chunk `timeout -s KILL` (and so no singleton
#       routing of high-multiplicity queries, which only served that timeout).
#       Measured on rice, this is not faster than the script's own chunks on blast-rs (the
#       search dominates; README.md, "Timings"), so it is batched mainly to drop the cap.
#   bin/TE_purifier.pl (EDTA_processK.pl)
#     - purify_batched(): every RepeatMasker region of TE1 goes into one query file, and
#       one blastn per database (TE1, then TE2) replaces the two per-region blastn calls.
#       The same filters and the same .stat rows; no 188 s KILL cap, so the megablast
#       salvage (-word_size 20, run only after a KILL) never runs.
#   bin/cleanup_nested.pl (EDTA.pl, final step)
#     - blast_batched(): each iteration's queries go, in the script's fixed (MD5) order, into
#       one blastn against that iteration's snapshot, and the results feed the unchanged main
#       loop, which applies them one query at a time in that order. Every per-query search
#       was already against the snapshot, so batching changes no hit; the order-dependent
#       decisions (skip a touched query or subject) stay in the main loop. No 120 s KILL cap,
#       so no megablast salvage. It falls back to the per-query threads if an ID or sequence
#       holds a character the original shell command would have altered (\ ' " ` $), if the
#       search fails, or if a qseqid is not a query ID.
#   bin/ltrbound_denovo.py (EDTA.pl, final step)
#     - NOT batched: it aligns each entry with itself (-query p -subject p), and one call
#       would need a query/subject pairing mode that blast-rs does not have. Its per-entry
#       calls only need a fast-starting (static) blast-rs blastn. The edit only names and
#       removes blast-rs's result file (below).
#   All four: blast-rs keeps a result file behind its text output, by default
#     <query>.vs.<db>.parquet in the working directory. Each blast-rs call gets its own
#     -store path and the file is removed, so nothing is left in EDTA's directories and
#     concurrent per-sequence calls do not share one file (their /dev/fd/N queries all
#     have the stem "63", so unpatched they collide and lose hits; see README.md).
#   TE_purifier.pl's per-region path also gets a ">q" defline when blastn is blast-rs,
#     which refuses a query file with no FASTA defline (NCBI reads it as one sequence).
#
# Each file is backed up once, as <file>.blastrs-orig, before its first edit. --revert
# reverses exactly these edits, so this coexists with MaskerAide's and the TEsorter2 patch.
set -euo pipefail

die() { echo "patch_edta_blastrs: $*" >&2; exit 1; }
MODE=apply EDTA="" TEST=1
while (( $# )); do
  case "$1" in
    --edta) EDTA=${2:?}; shift 2 ;;
    --revert) MODE=revert; shift ;;
    --status) MODE=status; shift ;;
    --no-test) TEST=0; shift ;;
    -h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) die "unknown option $1 (see --help)" ;;
  esac
done

if [[ -z $EDTA ]]; then
  w=$(command -v EDTA.pl 2>/dev/null) || die "EDTA.pl is not on PATH; give --edta DIR"
  w=$(readlink -f "$w")
  if [[ -f $(dirname "$w")/EDTA_raw.pl ]]; then EDTA=$(dirname "$w")
  elif [[ -f $(dirname "$w")/../share/EDTA/EDTA_raw.pl ]]; then EDTA=$(cd "$(dirname "$w")/../share/EDTA" && pwd)
  else die "found $w, but no EDTA_raw.pl beside it or in ../share/EDTA; give --edta DIR"; fi
fi
for f in bin/flanking_filter.pl bin/TE_purifier.pl bin/cleanup_nested.pl bin/ltrbound_denovo.py; do
  [[ -f $EDTA/$f ]] || die "$EDTA has no $f"
done
PY=$(command -v python3) || die "python3 is not on PATH"

# The edits, as (file, old, new). Python does the replacing: exact strings, no regex.
# Perl blocks are written with 4-space indents and turned into EDTA's tabs.
"$PY" - "$MODE" "$EDTA" <<'PYEOF'
import os, re, shutil, sys
mode, edta = sys.argv[1], sys.argv[2]
MARK = "blast-rs batch patch"
tabs = lambda s: re.sub(r'(?m)^((?:    )+)', lambda m: '\t' * (len(m.group(1)) // 4), s)
E = []
ff = os.path.join(edta, "bin", "flanking_filter.pl")
tp = os.path.join(edta, "bin", "TE_purifier.pl")
cn = os.path.join(edta, "bin", "cleanup_nested.pl")
DETECT = ('my $blastrs_bin = (`${blastplus}blastn -version 2>&1` =~ /blast_rs/) ? 1 : 0; # blast-rs batch patch: blastn is blast-rs\n'
          'my $blastrs = ($blastrs_bin and ($ENV{EDTA_BLASTRS_BATCH} // 1) ne "0") ? 1 : 0; # blast-rs batch patch: batched searches\n')
# blast-rs keeps a result file behind its text output, by default <query>.vs.<db>.parquet in the
# working directory. Every blast-rs call below names its own with -store, so that none is left in
# EDTA's directories and concurrent per-sequence calls (whose /dev/fd/N queries share a stem) do not
# write the same file.

# ---- flanking_filter.pl ----
E.append((ff,
 '$blastplus="$blastplus/" if $blastplus ne \'\' and $blastplus !~ /\\/$/;\n',
 '$blastplus="$blastplus/" if $blastplus ne \'\' and $blastplus !~ /\\/$/;\n' + DETECT))
E.append((ff,
 '\tfor my $j (@$jobs){\n'
 '\t\tif ($j->[3] > $route_maxmult){ push @singleton, $j; } else { push @big, $j; }\n'
 '\t\t}\n'
 '\tmy $cs = &choose_chunk_size(scalar @$jobs);\n',
 '\tfor my $j (@$jobs){\n'
 '\t\tif ($j->[3] > $route_maxmult and !$blastrs){ push @singleton, $j; } else { push @big, $j; }\n'
 '\t\t}\n'
 '\tmy $cs = $blastrs ? scalar @$jobs : &choose_chunk_size(scalar @$jobs); # blast-rs batch patch: one chunk, one call\n'))
E.append((ff,
 '\tmy $cmd = "timeout -s KILL ${timeout}s ${blastplus}blastn -query $qfile -db $genome -outfmt 6 -word_size $word_size -evalue 1e-5 -dust no 2> /dev/null";\n',
 '\tmy $cmd = "timeout -s KILL ${timeout}s ${blastplus}blastn -query $qfile -db $genome -outfmt 6 -word_size $word_size -evalue 1e-5 -dust no 2> /dev/null";\n'
 '\t$cmd = "${blastplus}blastn -query $qfile -db $genome -outfmt 6 -word_size $word_size -evalue 1e-5 -dust no -num_threads $threads 2> /dev/null" if $blastrs; # blast-rs batch patch: threaded, no KILL cap\n'
 '\t$cmd =~ s/ 2> \\/dev\\/null$/ -store $qfile.parquet 2> \\/dev\\/null/ if $blastrs_bin; # blast-rs batch patch: its result file goes to the temp dir\n'))

# ---- TE_purifier.pl ----
E.append((tp,
 '$mindiff = 9**9**9 if $mindiff =~ /^inf(inity)?$/i; # -mindiff inf: TE2 always wins\n',
 '$mindiff = 9**9**9 if $mindiff =~ /^inf(inity)?$/i; # -mindiff inf: TE2 always wins\n' + DETECT))
E.append((tp,
 '\tmy $exec = "timeout -s KILL 188s ${blastplus}blastn -db $db -query <(echo -e \\"$seq\\") -outfmt 6 $opts";\n',
 '\t$seq = ">q\\\\n$seq" if $blastrs_bin; # blast-rs batch patch: blast-rs refuses a query with no FASTA defline\n'
 '\tmy $exec = "timeout -s KILL 188s ${blastplus}blastn -db $db -query <(echo -e \\"$seq\\") -outfmt 6 $opts";\n'
 '\tmy $store = "$db.blastrs." . threads->tid() . ".parquet"; # blast-rs batch patch: one result file per thread\n'
 '\t$exec .= " -store $store" if $blastrs_bin;\n'))
E.append((tp,
 '\t} else {\n'
 '\t# multi-threading using queue, put candidate regions into queue for parallel computation\n',
 '\t} elsif ($blastrs and &purify_batched(\\%RM)){ # blast-rs batch patch: one blastn per database\n'
 '\t} else {\n'
 '\t# multi-threading using queue, put candidate regions into queue for parallel computation\n'))
E.append((tp,
 '\treturn (\\@out, $rc);\n}\n',
 '\tunlink $store if $blastrs_bin; # blast-rs batch patch\n'
 '\treturn (\\@out, $rc);\n}\n' + tabs(r'''
# blast-rs batch patch: purifier() for every region at once. The same regions, filters and .stat rows,
# from one blastn per database (-num_threads $threads) instead of one per region and database. No
# per-query KILL cap, so the megablast salvage never runs. Returns 0, having written nothing, if a
# search fails; the caller then runs the per-region threads.
sub purify_batched {
    my ($RM) = @_;
    my @reg;
    foreach my $id (sort keys %$RM){
        next unless exists $TE1{$id};
        my $ori_seq = $TE1{$id};
        my $coor = $RM->{$id};
        while ($coor =~ s/([0-9]+)-([0-9]+)//){
            my ($from, $to, $seqlen) = ($1, $2, $2-$1+1);
            my $seq = substr $ori_seq, $from-1, $seqlen;
            next unless defined $seq;
            push @reg, [$id, $from, $to, $seq];
        }
    }
    my $qf = "$TE1-$TE2.blastrs.fa";
    my ($nq, %sum) = (0); # "$db\tq$n" => total length of the qualified matches of region $n in $db
    open my $qfh, ">", $qf or return 0;
    for my $n (0..$#reg){
        next unless length $reg[$n][3]; # an empty query matches nothing
        print $qfh ">q$n\n$reg[$n][3]\n";
        $nq++;
    }
    close $qfh;
    foreach my $db ($nq ? ($TE1, $TE2) : ()){
        open my $bh, "-|", "${blastplus}blastn -db $db -query $qf -outfmt 6 -word_size 7 -evalue 1e-5 -dust no -num_threads $threads -store $qf.parquet 2> /dev/null" or do { unlink $qf; return 0; };
        while (<$bh>){
            my ($q, $iden, $len) = (split)[0,2,3];
            next unless defined $len and $iden =~ /^[0-9]/ and $len =~ /^[0-9]/;
            next if $iden < $miniden or $len < $minlen;
            $sum{"$db\t$q"} += $len;
        }
        close $bh;
        my $rc = $?;
        unlink "$qf.parquet";
        if ($rc != 0){ unlink $qf; return 0; }
    }
    unlink $qf;
    for my $n (0..$#reg){
        my ($id, $from, $to) = @{$reg[$n]};
        my ($seq_te1_len, $seq_te2_len) = ($sum{"$TE1\tq$n"} // 0, $sum{"$TE2\tq$n"} // 0);
        my ($seq_te1_percent, $seq_te2_percent) = ($seq_te1_len/$TE1_len, $seq_te2_len/$TE2_len);
        my $diff = 1000;
        $diff = $seq_te1_percent/$seq_te2_percent if $seq_te2_percent > 0;
        print STAT "$id:$from..$to\t$seq_te1_len\t$seq_te2_len\t$seq_te1_percent\t$seq_te2_percent\t$diff\n";
    }
    return 1;
}
''')))

# ---- cleanup_nested.pl ----
E.append((cn,
 'die "ERROR: blastn is not exist in the BLAST+ path $blastplus!\\n" unless -X "${blastplus}blastn";\n',
 'die "ERROR: blastn is not exist in the BLAST+ path $blastplus!\\n" unless -X "${blastplus}blastn";\n' + DETECT))
E.append((cn,
 "\t\t\tmy @Blast=qx(bash -c '$exec' 2> /dev/null);\n",
 '\t\t\t$exec .= " -store $db.blastrs." . threads->tid() . ".parquet" if $blastrs_bin; # blast-rs batch patch: one result file per thread\n'
 "\t\t\tmy @Blast=qx(bash -c '$exec' 2> /dev/null);\n"))
E.append((cn,
 '\tmy @threads;\n'
 '\tforeach (1..$threads){\n'
 '\t\tpush @threads, threads->create(\\&blaster);\n'
 '\t}\n',
 '\tmy @threads;\n'
 '\tunless ($blastrs and &blast_batched("$IN.iter$i")){ # blast-rs batch patch: one blastn for the iteration\n'
 '\tforeach (1..$threads){\n'
 '\t\tpush @threads, threads->create(\\&blaster);\n'
 '\t}\n'
 '\t}\n'))
E.append((cn,
 "\t\t$results->enqueue(defined $hits ? [$n, $id, $hits] : [$n, $id, undef, $@ || 'unknown error']);\n\t}\n}\n",
 "\t\t$results->enqueue(defined $hits ? [$n, $id, $hits] : [$n, $id, undef, $@ || 'unknown error']);\n\t}\n}\n" + tabs(r'''
# blast-rs batch patch: blaster() for the whole iteration in one blastn (-num_threads $threads). The queued
# queries go into one FASTA in queue order, each query's rows get blaster()'s filters, and the results go
# to the unchanged main loop, which applies them one query at a time in the same fixed order. Every
# per-query search was already against the iteration's snapshot, so no hit depends on what an earlier
# query removed; skipping touched queries and subjects stays in the main loop. No per-query KILL cap, so
# no megablast salvage. Returns 0 with the queue as it was (the caller then starts the per-query threads)
# if an ID or sequence holds a character the per-query shell command would alter, the search fails, or a
# qseqid is not a query ID.
sub blast_batched {
    my ($db) = @_;
    my @jobs;
    while (defined(my $job = $queue->dequeue_nb())){ push @jobs, $job; }
    my $qf = "$db.blastrs.fa";
    my $fail = sub { unlink $qf; $queue = Thread::Queue->new(@jobs); $queue->end(); return 0; };
    my (%n_of, %hits);
    open my $qfh, ">", $qf or return $fail->();
    foreach my $job (@jobs){
        my ($n, $id) = @$job;
        my $s = $seq{$id};
        next if !defined $s or $touched_seq{$id} or length $s == 0;
        if ("$id$s" =~ /[\\'"`\$]/){ close $qfh; return $fail->(); }
        print $qfh ">$id\n$s\n";
        $n_of{$id} = $n;
    }
    close $qfh;
    if (%n_of){
        open my $bh, "-|", "${blastplus}blastn -query $qf -db $db -word_size 7 -evalue 1e-5 -dust no -num_threads $threads -outfmt \"6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send qlen slen\" -store $qf.parquet 2> /dev/null" or return $fail->();
        my $bad = 0;
        while (<$bh>){
            my ($query, $subject, $iden, $len, $sbj_start, $sbj_end, $sbj_len) = (split)[0,1,2,3,8,9,11];
            next if grep { !defined } ($query, $subject, $iden, $len, $sbj_start, $sbj_end, $sbj_len);
            unless (exists $n_of{$query}){ $bad = 1; last; }
            next if $query eq $subject;
            next if $iden < $min_iden;
            next if $len < $minlen; # the length of HSPs should be more than 80 bp
            push @{$hits{$query}}, join("\t", $subject, $iden, $len, $sbj_start, $sbj_end, $sbj_len);
        }
        close $bh;
        my $rc = $?;
        unlink "$qf.parquet";
        return $fail->() if $bad or $rc != 0;
    }
    unlink $qf;
    foreach my $job (@jobs){
        my ($n, $id) = @$job;
        $results->enqueue([$n, $id, exists $n_of{$id} ? join("\n", @{$hits{$id} // []}) : undef]);
    }
    return 1;
}
''')))

# ---- ltrbound_denovo.py: stays one call per entry; only blast-rs's result file is placed and removed ----
lb = os.path.join(edta, "bin", "ltrbound_denovo.py")
E.append((lb,
 "BLASTN = os.environ.get('EDTA_BLASTN', 'blastn')\n",
 "BLASTN = os.environ.get('EDTA_BLASTN', 'blastn')\n"
 "try:  # blast-rs batch patch: blast-rs keeps a result file per call; put it beside the temp query, then remove it\n"
 "    BLASTRS = b'blast_rs' in subprocess.run([BLASTN, '-version'], capture_output=True).stdout\n"
 "except OSError:\n"
 "    BLASTRS = False\n"))
E.append((lb,
 "            [BLASTN, '-query', p, '-subject', p, '-evalue', '1e-5',\n",
 "            [BLASTN] + (['-store', p + '.parquet'] if BLASTRS else []) + [  # blast-rs batch patch\n"
 "             '-query', p, '-subject', p, '-evalue', '1e-5',\n"))
E.append((lb,
 "        os.unlink(p)\n",
 "        os.unlink(p)\n"
 "        if BLASTRS and os.path.exists(p + '.parquet'):  # blast-rs batch patch\n"
 "            os.unlink(p + '.parquet')\n"))

text = {f: open(f).read() for f in {e[0] for e in E}}
state = [(f, old, new, text[f].count(old), text[f].count(new)) for f, old, new in E]

if mode == "status":
    for f, old, new, n_old, n_new in state:
        s = "applied" if n_new == 1 else ("not applied" if n_old == 1 else "ANCHOR NOT FOUND")
        line = next(l for l in new.splitlines() if MARK in l or l.startswith('sub '))
        print(f"  {s:17s} {os.path.relpath(f, edta)}: {line.strip()[:80]}")
    sys.exit(0)

bad = [(f, old) for f, old, new, n_old, n_new in state if n_new != 1 and n_old != 1]
if bad:
    for f, old in bad:
        print(f"patch_edta_blastrs: anchor not found in {f}:\n    {old.strip().splitlines()[0][:100]}", file=sys.stderr)
    print("patch_edta_blastrs: nothing changed (this EDTA differs from the one the patch was made for)", file=sys.stderr)
    sys.exit(1)
changed = set()
# reverse order on revert, so an edit that extends an earlier one's text comes off first
for f, old, new, n_old, n_new in (state if mode == "apply" else state[::-1]):
    if mode == "apply" and text[f].count(new) == 0:
        if not os.path.exists(f + ".blastrs-orig"):
            shutil.copy2(f, f + ".blastrs-orig")
        text[f] = text[f].replace(old, new); changed.add(f)
    elif mode == "revert" and text[f].count(new) == 1:
        text[f] = text[f].replace(new, old); changed.add(f)
for f in changed:
    open(f, "w").write(text[f])
verb = "patched" if mode == "apply" else "reverted"
for f in sorted(changed):
    print(f"  {verb} {os.path.relpath(f, edta)}")
if not changed:
    print(f"  nothing to do: already {'patched' if mode == 'apply' else 'unpatched'}")
PYEOF

[[ $MODE == apply && $TEST == 1 ]] || exit 0

# Self-test: the patched Perl still compiles, and say which path the blastn on PATH takes.
for f in bin/flanking_filter.pl bin/TE_purifier.pl bin/cleanup_nested.pl; do
  perl -c "$EDTA/$f" >/dev/null 2>&1 || die "self-test: $f no longer compiles (perl -c $EDTA/$f); --revert undoes the edits"
done
"$PY" -c "import ast,sys; ast.parse(open(sys.argv[1]).read())" "$EDTA/bin/ltrbound_denovo.py" \
  || die "self-test: bin/ltrbound_denovo.py no longer parses; --revert undoes the edits"
echo "  self-test passed: flanking_filter.pl, TE_purifier.pl and cleanup_nested.pl compile; ltrbound_denovo.py parses"
if b=$(command -v blastn 2>/dev/null); then
  if "$b" -version 2>&1 | grep -q blast_rs; then echo "  blastn on PATH ($b) is blast-rs: the batched path will be used"
  else echo "  blastn on PATH ($b) is not blast-rs: EDTA keeps its original per-sequence path"; fi
fi
