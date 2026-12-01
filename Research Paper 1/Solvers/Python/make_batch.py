"""Write the rows of R10.6_new_certified_rows.tsv that the user does not have yet, for one source list.
Usage: make_batch.py frontier_dir tag source_list   (e.g. zenodo zenodo_new.txt)
Rows already sent are listed (a+b per line) in sent_rows.txt; the new ones are appended there after writing
R10.6_new_rows_batch_<tag>_<n>.tsv (n = 1, 2, ... so earlier batches are never overwritten). Prints the file name."""
import sys, os
fd, tag, src = sys.argv[1], sys.argv[2], sys.argv[3]
want = {l.strip() for l in open(os.path.join(fd, src)) if l.strip()}
sentp = os.path.join(fd, "sent_rows.txt")
sent = {l.strip() for l in open(sentp)} if os.path.exists(sentp) else set()
L = open(os.path.join(fd, "R10.6_new_certified_rows.tsv"), encoding="utf-8").read().splitlines()
new = [l for l in L[1:] if "+".join(l.split("\t")[:2]) in want and "+".join(l.split("\t")[:2]) not in sent]
if not new:
    print("nothing new"); sys.exit(0)
k = 1
while os.path.exists(os.path.join(fd, f"R10.6_new_rows_batch_{tag}_{k}.tsv")):
    k += 1
out = os.path.join(fd, f"R10.6_new_rows_batch_{tag}_{k}.tsv")
open(out, "w", encoding="utf-8").write("\n".join([L[0]] + new) + "\n")
with open(sentp, "a") as f:
    f.write("".join("+".join(l.split("\t")[:2]) + "\n" for l in new))
print(out, len(new))
