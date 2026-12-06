"""build.py で変換した原版に，照合用の中間値を書き出す WRITE 文を差し込む(計算は変えない).

    python3 add_dumps.py dyn3.f dyn_dbg.f
    gfortran -std=legacy -w -ffixed-line-length-none -fno-automatic -finit-local-zero \
        -fdefault-real-8 -fdefault-double-8 dyn_dbg.f stubs.f -o dyn_d   # 倍精度＝照合の基準

出力: fort.90 前処理後の布置(L, I, X, Y)
      fort.91 時間のスプラインの平滑値と速度(L, I, X, Y, VX, VY)
      fort.92 格子への補間(L, I, J, VX, VY, IDOM)
      fort.93 平滑後の格子(L, I, J, VX, VY)
      fort.94 特異点の候補・型・回転数・代数和(試行ごと)
"""
import sys

src, dst = sys.argv[1], sys.argv[2]
L = open(src).read().split("\n")


def find(pred, lo=0, hi=None):
    hi = hi or len(L)
    return [i for i in range(lo, hi) if pred(L[i])][0]


s1 = find(lambda l: l.startswith("      SUBROUTINE STEP1V"))
s2 = find(lambda l: l.startswith("      SUBROUTINE STEP2V"))
ins = [
    (find(lambda l: "C     EXECUTE SUBROUTINE STEP1V." in l),
     ["      WRITE(90,*) N,M", "      DO 9001 L9=1,M", "      DO 9001 I9=1,N",
      "9001  WRITE(90,*) L9,I9,XD(I9,L9),YD(I9,L9)"]),
    (find(lambda l: l.rstrip() == "      FN=N", s1),
     ["      DO 9002 I9=1,N", "      DO 9002 L9=1,M",
      "9002  WRITE(91,*) L9,I9,XC(I9,L9),YC(I9,L9),DX(I9,L9),DY(I9,L9)"]),
    (find(lambda l: l.startswith("      DIFX=(XRUE-XLLE)"), s1),
     ["      DO 9003 L9=1,M", "      DO 9003 I9=1,MX", "      DO 9003 J9=1,MY",
      "9003  WRITE(92,*) L9,I9,J9,PLX(I9,J9,L9),PLY(I9,J9,L9),LDOM(I9,J9,L9)"]),
    (find(lambda l: l.startswith("107   CONTINUE"), s1) + 1,
     ["      DO 9004 L9=1,M", "      DO 9004 I9=1,MX", "      DO 9004 J9=1,MY",
      "9004  WRITE(93,*) L9,I9,J9,PLXR(I9,J9,L9),PLYR(I9,J9,L9)"]),
    (find(lambda l: l.startswith("103   CONTINUE"), s2) + 1,
     ["      WRITE(94,*) 'PAT',L,ITRIAL,NCANF", "      DO 9005 I9=1,NCANF",
      "9005  WRITE(94,*) X1(I9),Y1(I9),D1(I9),D2(I9),D3(I9),D4(I9),' ',PATL(I9,L)"]),
    (find(lambda l: "CALL ROTFLD(NK,XCLH" in l, s2) + 3, ["      WRITE(94,*) 'ROT',NROT"]),
    (find(lambda l: "CALL ALGSUM(PATLH" in l, s2) + 1, ["      WRITE(94,*) 'ALG',NALG"]),
]
for i, code in sorted(ins, key=lambda x: -x[0]):
    L[i:i] = code
open(dst, "w").write("\n".join(L))
