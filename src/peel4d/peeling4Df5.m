(* ================================================================
   peeling4Df5.m
   ================================================================
   4次元正多胞体 Apple-Peel ペーリング -- 等変なタイブレーク版
   （2026-12-29．peeling4Df4.m の後継．左条件・主基準は f4 と同じ）

   f4 からの変更点
   ---------------
   f4 は geo-score が 0 または同値のとき xy クロス積
     c2_x*cj_y - c2_y*cj_x
   で決めていた．Face-up は w 軸しか固定しないので xy 平面は座標の
   取り方に依存し，この量は回転不変でない．16胞体 RZ の 20/64 は
   これによる等変性の破れだった（192 個の回転に対し success の破れ 5280）．

   f5 では各段を許容誤差 10^-10 の辞書式で比較し，xy は使わない（k=2 を除く）：

     k=2（C3 の選択．Det[{c1,c2,c2,cj}]=0 なので左条件は全候補通過）
       RZ, RS とも: max w → max xy
       w で同値な候補は Stab(C1,C2) の1つの軌道をなす（5/8/16/24/120/600
       胞体で確認）ので，xy はその中から代表を1つ選ぶだけで結果を変えない．
       f4 の RS は xy を主基準にしていた（軌道をまたいで選びうる）．

     k>=3
       RZ:        max w → max D_k → tail
       RZ 予備:   min w → max |D_k| → tail
       RS:        max D_k → max w → tail
       RS 予備:   max |D_k| → min w → tail
       tail = max D_3 → max c_j.c_k → max c_j.c_2
       ここで D_k = Det[{c1,c2,c_k,c_j}]，D_3 = Det[{c1,c2,c3,c_j}]．

   等変性：w = c_j.c_1/|c_1|，D_k，D_3，内積はすべて SO(4) 不変．

   一意性（2026-12-29 訂正．旧コメントは比較していない c_j.c3 を挙げていた）：
   比較する量は w, D_k, D_3, c_j.c_k, c_j.c_2．このうち w, c_j.c_2,
   c_j.c_k は c1, c2, c_k との内積，D_k は c1, c2, c_k に直交する法線 n_k
   との内積である．c1, c2, c_k が一次独立なら c1, c2, c_k, n_k は R^4 を
   張るので，これらの値は c_j を一意に決め，相異なる候補は必ず分かれる
   （D_3 は不要）．c_k が c1, c2 の張る平面にあるときは D_k = 0 となり
   この議論は使えない．D_3 で汎関数が1つ増えるが一意性は保証されない．
   その場合を含め，等変性は check_equivariance_4d.wls で計算により確認した
   （全6種・両規則で success と order の破れゼロ）．論文も一意性は主張せず，
   確認した等変性だけを述べている．

   左条件（f4 と同じ）:  Det[{c_1, c_2, c_k, c_j}] >= -eps,  eps = 10^-10

   引数・戻り値は f4 と同じ:
     peeling4Df5[origVers, faces, cells, top, rule:"RZ", noFB:False]
     → { {localVers, order, successBool}, ... }  C2 候補ごとに1要素
   ================================================================ *)

Clear[peeling4Df5, p4f5Lex, p4f5CellAdj];

(* 辞書式選択：スコア関数のリストを順に最大化（各段 tol 以内は同値） *)
p4f5Lex[cands_, fs_, tol_] := Module[{t = cands, v, m},
  Do[If[Length[t] > 1,
       v = f /@ t; m = Max[v]; t = Pick[t, # >= m - tol & /@ v]],
     {f, fs}];
  First[t]];

(* セル隣接（2-面を共有）を面→セルの逆引きで作る *)
p4f5CellAdj[cells_] := Module[{fc = <||>},
  Do[Do[fc[f] = Append[Lookup[fc, f, {}], c], {f, cells[[c]]}], {c, Length[cells]}];
  Table[Union[Flatten[Lookup[fc, cells[[c]]]]] ~Complement~ {c}, {c, Length[cells]}]];

peeling4Df5[origVers_, faces_, cells_, top_, rule_:"RZ", noFB_:False] :=
  Module[
    {eps = 10^-10, wHat = {0, 0, 0, 1}, nc = Length[cells], cellVerts,
     localVers, cc1, angle4D, cc, adj, c1, c2, c3, order, visited,
     last, pend, cans, fb, k, w, xy, dk, d3, tail, next, stuck, c2i},

    cellVerts[i_] := Union @@ faces[[ cells[[i]] ]];

    (* Face-up（f4 と同一） *)
    localVers = (# - Mean[origVers]) & /@ origVers;
    cc1 = Mean[ localVers[[ cellVerts[top] ]] ];
    localVers = Which[
      Abs[(cc1 / Norm[cc1]) . wHat - 1] < 0.0001, localVers,
      Abs[(cc1 / Norm[cc1]) . wHat + 1] < 0.0001, -localVers,
      True,
        angle4D = ArcCos[Clip[cc1 . wHat / Norm[cc1], {-1, 1}]];
        RotationMatrix[angle4D, {cc1 / Norm[cc1], wHat}] . # & /@ localVers
    ];
    cc  = Mean[ localVers[[ cellVerts[#] ]] ] & /@ Range[nc];
    adj = p4f5CellAdj[cells];
    c1  = cc[[top]];

    Table[
      order   = {top, c2i};
      visited = <|top -> True, c2i -> True|>;
      c2      = cc[[c2i]];
      last    = c2i;
      stuck   = False;

      While[Length[order] < nc,
        pend = Select[adj[[last]], !KeyExistsQ[visited, #] &];
        If[pend === {}, Break[]];
        k  = Length[order];
        w  = cc[[#, 4]] &;
        xy = (c2[[1]] cc[[#, 2]] - c2[[2]] cc[[#, 1]]) &;
        dk = Quiet[Det[{c1, c2, cc[[last]], cc[[#]]}]] &;

        cans = If[k == 2, pend, Select[pend, dk[#] >= -eps &]];
        fb   = cans === {};
        If[fb && noFB, stuck = True; Break[]];
        If[fb, cans = pend];

        next = If[k == 2,
          p4f5Lex[cans, {w, xy}, eps],
          c3   = cc[[ order[[3]] ]];
          d3   = Quiet[Det[{c1, c2, c3, cc[[#]]}]] &;
          tail = {d3, cc[[#]] . cc[[last]] &, cc[[#]] . c2 &};
          p4f5Lex[cans,
            Join[
              Which[
                rule === "RZ" && !fb, {w, dk},
                rule === "RZ",        {-w[#] &, Abs[dk[#]] &},
                !fb,                  {dk, w},
                True,                 {Abs[dk[#]] &, -w[#] &}],
              tail],
            eps]
        ];

        AppendTo[order, next];
        visited[next] = True;
        last = next;
      ];

      {localVers, order, !stuck && Length[order] == nc},
      {c2i, adj[[top]]}
    ]
  ];

Print["peeling4Df5.m loaded (equivariant tie-break; see header)."];
