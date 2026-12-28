namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 目印の並びを手掛かりに、リードを対象に塩基の単位で並べる
    /// </summary>
    /// <remarks>
    /// 目印の間は全体の編集距離で、両端の外は伸ばすほど得になる所まで (局所の延長) で並べる。
    /// 延長は、端に残ったアダプターやキメラの続きのような合わない塩基の手前で止まる。
    /// </remarks>
    internal static class ReadAligner
    {
        #region 定数

        /// <summary>
        /// 端の外へ延ばす対象の塩基数の上限
        /// </summary>
        private const int C_端の延長の上限 = 200;

        /// <summary>
        /// 延長の、一致の得点
        /// </summary>
        private const int C_一致の得点 = 1;

        /// <summary>
        /// 延長の、不一致・挿入・欠失の減点
        /// </summary>
        private const int C_不一致の減点 = 2;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 当たりの区間とその両端の外を塩基の単位で並べる
        /// </summary>
        /// <param name="p_対象">対象の符号の列</param>
        /// <param name="p_リード">当たりの向きに揃えたリード</param>
        /// <param name="p_当たり">当たり</param>
        /// <returns>並び</returns>
        public static BaseAlignment Get_整列(ReadOnlySpan<byte> p_対象, ReadOnlySpan<byte> p_リード, ReadMapping p_当たり)
        {
            var l_対象群 = p_当たり.A_対象位置群;
            var l_リード群 = p_当たり.A_リード位置群;
            var (l_始まり, l_リード始まり) = Get_左端(p_対象, p_リード, p_当たり);
            List<int> l_位置群 = new(p_当たり.A_対象終了 - l_始まり + (2 * C_端の延長の上限));
            V_足す_全体整列(p_対象[l_始まり..l_対象群[0]], p_リード[l_リード始まり..l_リード群[0]], l_リード始まり, l_位置群);

            var l_対象の先 = l_対象群[0];
            var l_リードの先 = l_リード群[0];
            for (var l_番 = 0; l_番 < l_対象群.Length; l_番++)
            {
                var l_t = l_対象群[l_番];
                var l_r = l_リード群[l_番];
                var l_Is同じ対角線 = l_t - l_r == l_対象の先 - l_リードの先;
                if (!(l_Is同じ対角線 && l_t <= l_対象の先))
                {
                    if (l_t < l_対象の先 || l_r < l_リードの先)
                    {
                        continue;
                    }

                    V_足す_全体整列(p_対象[l_対象の先..l_t], p_リード[l_リードの先..l_r], l_リードの先, l_位置群);
                    l_対象の先 = l_t;
                    l_リードの先 = l_r;
                }

                while (l_対象の先 < l_t + Minimizer.C_k長)
                {
                    l_位置群.Add(l_リードの先);
                    l_対象の先++;
                    l_リードの先++;
                }
            }

            var (l_終わり, l_リード終わり) = Get_右端(p_対象, p_リード, l_対象の先, l_リードの先);
            V_足す_全体整列(p_対象[l_対象の先..l_終わり], p_リード[l_リードの先..l_リード終わり], l_リードの先, l_位置群);
            l_位置群.Add(l_リード終わり);
            return new BaseAlignment(l_始まり, [.. l_位置群]);
        }

        /// <summary>
        /// 最初の目印から左へ、並びが得になる所まで延ばした端
        /// </summary>
        /// <param name="p_対象">対象の符号の列</param>
        /// <param name="p_リード">当たりの向きに揃えたリード</param>
        /// <param name="p_当たり">当たり</param>
        /// <returns>対象とリードの、並びが始まる位置</returns>
        public static (int A_対象, int A_リード) Get_左端(ReadOnlySpan<byte> p_対象, ReadOnlySpan<byte> p_リード, ReadMapping p_当たり)
        {
            var l_t = p_当たり.A_対象位置群[0];
            var l_r = p_当たり.A_リード位置群[0];
            var l_対象 = p_対象[Math.Max(0, l_t - C_端の延長の上限)..l_t].ToArray();
            var l_リード = p_リード[Math.Max(0, l_r - C_端の延長の上限 - (C_端の延長の上限 / 4))..l_r].ToArray();
            Array.Reverse(l_対象);
            Array.Reverse(l_リード);
            var (l_対象の長さ, l_リードの長さ) = Get_延長の長さ(l_対象, l_リード);
            return (l_t - l_対象の長さ, l_r - l_リードの長さ);
        }

        /// <summary>
        /// 並びの先から右へ、並びが得になる所まで延ばした端
        /// </summary>
        /// <param name="p_対象">対象の符号の列</param>
        /// <param name="p_リード">当たりの向きに揃えたリード</param>
        /// <param name="p_対象の先">対象の並び終えた位置</param>
        /// <param name="p_リードの先">リードの並び終えた位置</param>
        /// <returns>対象とリードの、並びが終わる位置 (含まない)</returns>
        public static (int A_対象, int A_リード) Get_右端(ReadOnlySpan<byte> p_対象, ReadOnlySpan<byte> p_リード, int p_対象の先, int p_リードの先)
        {
            var l_対象 = p_対象[p_対象の先..Math.Min(p_対象.Length, p_対象の先 + C_端の延長の上限)];
            var l_リード = p_リード[p_リードの先..Math.Min(p_リード.Length, p_リードの先 + C_端の延長の上限 + (C_端の延長の上限 / 4))];
            var (l_対象の長さ, l_リードの長さ) = Get_延長の長さ(l_対象, l_リード);
            return (p_対象の先 + l_対象の長さ, p_リードの先 + l_リードの長さ);
        }

        /// <summary>
        /// 編集距離 (置換・挿入・欠失をそれぞれ 1)
        /// </summary>
        /// <param name="p_a">列</param>
        /// <param name="p_b">列</param>
        /// <returns>距離</returns>
        public static int Get_編集距離(ReadOnlySpan<char> p_a, ReadOnlySpan<char> p_b)
        {
            var l_行 = new int[p_b.Length + 1];
            for (var l_j = 0; l_j <= p_b.Length; l_j++)
            {
                l_行[l_j] = l_j;
            }

            for (var l_i = 1; l_i <= p_a.Length; l_i++)
            {
                var l_斜め = l_行[0];
                l_行[0] = l_i;
                for (var l_j = 1; l_j <= p_b.Length; l_j++)
                {
                    var l_値 = Math.Min(l_斜め + (p_a[l_i - 1] == p_b[l_j - 1] ? 0 : 1), Math.Min(l_行[l_j], l_行[l_j - 1]) + 1);
                    l_斜め = l_行[l_j];
                    l_行[l_j] = l_値;
                }
            }

            return l_行[p_b.Length];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 始まりを揃えた 2 本を、得点が最大になる長さまで並べる
        /// </summary>
        /// <param name="p_対象">対象</param>
        /// <param name="p_リード">リード</param>
        /// <returns>使った対象とリードの長さ</returns>
        private static (int A_対象, int A_リード) Get_延長の長さ(ReadOnlySpan<byte> p_対象, ReadOnlySpan<byte> p_リード)
        {
            // 残りがすべて一致しても今の最大を超えないマスは、通っても答えにならないので計算しない。
            // 行ごとに、超えられるマスのある範囲だけを見る (範囲の外は、どの道も通れない値とみなす)
            const int C_通れない = int.MinValue / 2;
            var (l_n, l_m) = (p_対象.Length, p_リード.Length);
            Span<int> l_行 = l_m < 512 ? stackalloc int[l_m + 2] : new int[l_m + 2];
            l_行.Fill(C_通れない);
            var (l_左, l_右) = (0, -1);
            for (var l_j = 0; l_j <= l_m && (-C_不一致の減点 * l_j) + (C_一致の得点 * Math.Min(l_n, l_m - l_j)) > 0; l_j++)
            {
                l_行[l_j] = -C_不一致の減点 * l_j;
                l_右 = l_j;
            }

            var l_最大 = 0;
            var l_最大の位置 = (A_対象: 0, A_リード: 0);
            for (var l_i = 1; l_i <= l_n && l_左 <= l_右; l_i++)
            {
                var l_塩基 = p_対象[l_i - 1];
                var l_斜め = C_通れない;
                var l_横 = C_通れない;
                var (l_次の左, l_次の右) = (-1, -1);
                var l_終わり = Math.Min(l_m, l_右 + 1);
                for (var l_j = l_左; l_j <= l_m; l_j++)
                {
                    // 前の行の範囲を過ぎたら、横に進む道だけが残る
                    if (l_j > l_終わり && l_横 <= C_通れない)
                    {
                        break;
                    }

                    var l_上 = l_行[l_j];
                    var l_値 = Math.Max(l_上, l_横) - C_不一致の減点;
                    if (l_j > 0)
                    {
                        l_値 = Math.Max(l_値, l_斜め + (l_塩基 == p_リード[l_j - 1] ? C_一致の得点 : -C_不一致の減点));
                    }

                    l_斜め = l_上;
                    if (l_値 > l_最大)
                    {
                        l_最大 = l_値;
                        l_最大の位置 = (l_i, l_j);
                    }

                    if (l_値 + (C_一致の得点 * Math.Min(l_n - l_i, l_m - l_j)) > l_最大)
                    {
                        l_次の左 = l_次の左 < 0 ? l_j : l_次の左;
                        l_次の右 = l_j;
                    }
                    else
                    {
                        l_値 = C_通れない;
                    }

                    l_行[l_j] = l_値;
                    l_横 = l_値;
                }

                (l_左, l_右) = l_次の左 < 0 ? (0, -1) : (l_次の左, l_次の右);
            }

            return l_最大の位置;
        }

        /// <summary>
        /// 両端を揃えた 2 本を編集距離が最小になるように並べ、対象の列ごとのリードの位置を足す
        /// </summary>
        /// <param name="p_対象">対象</param>
        /// <param name="p_リード">リード</param>
        /// <param name="p_リードの位置">p_リード の先頭の、リードの中の位置</param>
        /// <param name="p_位置群">足す先 (対象の長さだけ足す)</param>
        private static void V_足す_全体整列(ReadOnlySpan<byte> p_対象, ReadOnlySpan<byte> p_リード, int p_リードの位置, List<int> p_位置群)
        {
            var l_n = p_対象.Length;
            var l_m = p_リード.Length;
            if (l_n == 0)
            {
                return;
            }

            if (p_対象.SequenceEqual(p_リード))
            {
                // 丸ごと同じなら、表を作っても斜めに進むだけになる
                for (var l_i = 0; l_i < l_n; l_i++)
                {
                    p_位置群.Add(p_リードの位置 + l_i);
                }

                return;
            }

            var l_表 = new int[(l_n + 1) * (l_m + 1)];
            var l_幅 = l_m + 1;
            for (var l_j = 0; l_j <= l_m; l_j++)
            {
                l_表[l_j] = l_j;
            }

            for (var l_i = 1; l_i <= l_n; l_i++)
            {
                l_表[l_i * l_幅] = l_i;
                for (var l_j = 1; l_j <= l_m; l_j++)
                {
                    var l_番 = (l_i * l_幅) + l_j;
                    l_表[l_番] = Math.Min(l_表[l_番 - l_幅 - 1] + (p_対象[l_i - 1] == p_リード[l_j - 1] ? 0 : 1), Math.Min(l_表[l_番 - l_幅], l_表[l_番 - 1]) + 1);
                }
            }

            var l_列 = new int[l_n];
            var l_x = l_n;
            var l_y = l_m;
            while (l_x > 0)
            {
                var l_番 = (l_x * l_幅) + l_y;
                if (l_y > 0 && l_表[l_番] == l_表[l_番 - l_幅 - 1] + (p_対象[l_x - 1] == p_リード[l_y - 1] ? 0 : 1))
                {
                    l_x--;
                    l_y--;
                    l_列[l_x] = p_リードの位置 + l_y;
                }
                else if (l_表[l_番] == l_表[l_番 - l_幅] + 1)
                {
                    l_x--;
                    l_列[l_x] = p_リードの位置 + l_y;
                }
                else
                {
                    l_y--;
                }
            }

            p_位置群.AddRange(l_列);
        }

        #endregion
    }
}
