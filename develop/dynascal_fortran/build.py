"""千野の DYNASCAL.F(1990-08-13 版)を今の gfortran で動かすための変換.

使い方(develop/dynascal_fortran/ で):
    python3 build.py "<DYNASCAL.F のパス>" dyn3.f
    gfortran -std=legacy -w -ffixed-line-length-none -fno-automatic \
        -finit-local-zero dyn3.f stubs.f -o dynascal
    ./dynascal < spiral.in > spiral.out

してあること:
  1. 73 桁目以降(カードの通し番号)を捨てる
  2. 名古屋大学のライブラリを2本貼り合わせたために重複している
     BAS0B・BAS1B・CDB2A・REOK1・DPRINT の2つめを消す(中身は1つめと同一)
  3. DATA 文の文字定数 'ABCD' を 4HABCD(ホレリス)に直す
     (実数の変数に文字を入れる古い書き方を gfortran が拒むため)
作図装置のルーチン(AXIS・NUMBER・PFIELD・PLOT・PLOTE・PLOTS・SYMBOL・WHERE)は
stubs.f の空のルーチンで置き換える. 原版のソースは公開リポジトリに入れない.
"""
import re
import sys
from collections import defaultdict

src, dst = sys.argv[1], sys.argv[2]
L = [l[:72] for l in open(src, encoding="ascii", errors="replace").read().split("\n")]

# 2. 重複したルーチンの2つめを消す
pat = re.compile(r"^ +(SUBROUTINE|FUNCTION|REAL FUNCTION|DOUBLE PRECISION FUNCTION)\s+(\w+)")
spans = defaultdict(list)
for i, l in enumerate(L):
    m = pat.match(l)
    if m:
        j = i
        while not re.match(r"^ +END *$", L[j]):
            j += 1
        spans[m.group(2)].append((i, j))
drop = []
for name, v in spans.items():
    if len(v) > 1:
        a = [x.rstrip() for x in L[v[0][0]:v[0][1] + 1]]
        for s in v[1:]:
            b = [x.rstrip() for x in L[s[0]:s[1] + 1]]
            if a != b:
                sys.exit(f"{name} の重複が同一でない")
            drop.append(s)
L = [l for i, l in enumerate(L) if not any(a <= i <= b for a, b in drop)]

# 3. DATA 文の文字定数をホレリスに
def holl(m):
    s = m.group(1).replace("''", "'")
    return f"{len(s)}H{s}"

out, indata = [], False
for l in L:
    if l[:1] in "Cc*":
        out.append(l)
        continue
    body = l[6:] if len(l) > 6 else ""
    cont = len(l) > 5 and l[5] not in " 0"
    if re.match(r"\s*DATA\b", body):
        indata = True
    elif not cont:
        indata = False
    if indata:
        l = l[:6] + re.sub(r"'((?:[^']|'')*)'", holl, body)
    out.append(l)
open(dst, "w").write("\n".join(out))
