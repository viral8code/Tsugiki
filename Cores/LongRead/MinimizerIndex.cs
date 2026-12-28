namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 対象の配列の目印の索引と、リードの当たる所の探索
    /// </summary>
    internal sealed class MinimizerIndex
    {
        #region 定数

        /// <summary>
        /// 対象の中でこれより多く出る目印は、低複雑度とみて使わない
        /// </summary>
        private const int C_出現回数の上限 = 32;

        /// <summary>
        /// 並びを作るときに遡って調べる目印の数
        /// </summary>
        private const int C_遡る数 = 50;

        /// <summary>
        /// 並びの中で隣り合う目印の間の上限 (塩基)
        /// </summary>
        private const int C_目印の間の上限 = 1000;

        /// <summary>
        /// 目印の間のずれ (挿入・欠失) の許容の下限 (塩基)
        /// </summary>
        private const int C_ずれの下限 = 40;

        /// <summary>
        /// 目印の間のずれの許容 (間の長さに対する割合)
        /// </summary>
        private const double C_ずれの割合 = 0.2D;

        /// <summary>
        /// 当たりとみなす並びの得点の下限
        /// </summary>
        private const double C_得点の下限 = 60D;

        /// <summary>
        /// 鍵の印を引く下位のビット数
        /// </summary>
        private const int C_印の指数 = 20;

        /// <summary>
        /// ずれの大きさごとの減点
        /// </summary>
        private static readonly double[] S_ずれの減点 = [.. Enumerable.Range(0, C_目印の間の上限 + 1).Select(static x => x > 0 ? 0.5D * Math.Log2(x + 1) : 0D)];

        #endregion

        #region 内部変数

        /// <summary>
        /// 目印のハッシュから、対象の上の位置と向き (位置 * 2 + 逆鎖) の一覧
        /// </summary>
        private readonly Dictionary<uint, List<int>> _表 = [];

        /// <summary>
        /// 目印の鍵の下位が表にあるかの印 (ない目印を、表を引かずに飛ばす)
        /// </summary>
        private readonly ulong[] _ある鍵 = new ulong[1 << (C_印の指数 - 6)];

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 対象の配列の索引を作る
        /// </summary>
        /// <param name="p_対象">符号の列</param>
        public MinimizerIndex(ReadOnlySpan<byte> p_対象)
        {
            foreach (var l_目印 in Minimizer.Get_目印群(p_対象))
            {
                var l_鍵 = (uint)(l_目印 >> 32);
                if (!this._表.TryGetValue(l_鍵, out var l_一覧))
                {
                    l_一覧 = [];
                    this._表.Add(l_鍵, l_一覧);
                    this._ある鍵[(l_鍵 & ((1U << C_印の指数) - 1U)) >> 6] |= 1UL << (int)(l_鍵 & 63U);
                }

                l_一覧.Add((int)(uint)l_目印);
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リードの当たる所を、得点の高い順に返す
        /// </summary>
        /// <param name="p_リード番号">リードの番号</param>
        /// <param name="p_目印群">リードの目印</param>
        /// <param name="p_リード長">リードの長さ</param>
        /// <returns>当たり (どちらの向きも。重なる目印は 1 つの当たりにしか使わない)</returns>
        public List<ReadMapping> Get_当たり群(int p_リード番号, ulong[] p_目印群, int p_リード長)
        {
            // 対象の位置を上位、リードの位置を下位に詰める (どちらも 0 以上なので、整数の順が位置の組の順になる)
            List<long> l_順 = [];
            List<long> l_逆 = [];
            foreach (var l_目印 in p_目印群)
            {
                var l_鍵 = (uint)(l_目印 >> 32);
                if ((this._ある鍵[(l_鍵 & ((1U << C_印の指数) - 1U)) >> 6] & (1UL << (int)(l_鍵 & 63U))) == 0UL)
                {
                    continue;
                }

                if (!this._表.TryGetValue(l_鍵, out var l_一覧) || l_一覧.Count > C_出現回数の上限)
                {
                    continue;
                }

                var l_位置 = (int)((uint)l_目印 >> 1);
                var l_Isリード逆 = (l_目印 & 1UL) != 0UL;
                foreach (var l_値 in l_一覧)
                {
                    if (((l_値 & 1) != 0) == l_Isリード逆)
                    {
                        l_順.Add(((long)(l_値 >> 1) << 32) | (uint)l_位置);
                    }
                    else
                    {
                        l_逆.Add(((long)(l_値 >> 1) << 32) | (uint)(p_リード長 - l_位置 - Minimizer.C_k長));
                    }
                }
            }

            List<ReadMapping> l_結果 = [];
            V_足す_並び(l_結果, l_順, p_リード番号, false, p_リード長);
            V_足す_並び(l_結果, l_逆, p_リード番号, true, p_リード長);
            l_結果.Sort(static (x, y) => y.A_得点.CompareTo(x.A_得点));
            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 一致した目印から、対象とリードの両方で順に進み、ずれの小さい並びを作る
        /// </summary>
        /// <param name="p_結果">当たりを足す先</param>
        /// <param name="p_一致群">一致した目印の位置の組 (上位が対象、下位がリード。並べ替える)</param>
        /// <param name="p_リード番号">リードの番号</param>
        /// <param name="p_Is逆">逆向きか</param>
        /// <param name="p_リード長">リードの長さ</param>
        private static void V_足す_並び(List<ReadMapping> p_結果, List<long> p_一致群, int p_リード番号, bool p_Is逆, int p_リード長)
        {
            var l_数 = p_一致群.Count;
            if (l_数 < 3)
            {
                return;
            }

            p_一致群.Sort();
            var l_対象群 = new int[l_数];
            var l_リード群 = new int[l_数];
            for (var l_i = 0; l_i < l_数; l_i++)
            {
                (l_対象群[l_i], l_リード群[l_i]) = ((int)(p_一致群[l_i] >> 32), (int)p_一致群[l_i]);
            }

            var l_得点 = new double[l_数];
            var l_前 = new int[l_数];
            for (var l_i = 0; l_i < l_数; l_i++)
            {
                l_得点[l_i] = Minimizer.C_k長;
                l_前[l_i] = -1;
                var (l_対象, l_リード) = (l_対象群[l_i], l_リード群[l_i]);
                for (var l_j = l_i - 1; l_j >= 0 && l_j >= l_i - C_遡る数; l_j--)
                {
                    var l_間1 = l_対象 - l_対象群[l_j];
                    if (l_間1 > C_目印の間の上限)
                    {
                        // 対象の順に並んでいるので、これより前はもっと離れている
                        break;
                    }

                    var l_間2 = l_リード - l_リード群[l_j];
                    if (l_間1 <= 0 || l_間2 <= 0 || l_間2 > C_目印の間の上限)
                    {
                        continue;
                    }

                    var l_ずれ = Math.Abs(l_間1 - l_間2);
                    if (l_ずれ > Math.Max(C_ずれの下限, C_ずれの割合 * Math.Max(l_間1, l_間2)))
                    {
                        continue;
                    }

                    var l_値 = l_得点[l_j] + Math.Min(Math.Min(l_間1, l_間2), Minimizer.C_k長) - (0.15D * l_ずれ) - S_ずれの減点[l_ずれ];
                    if (l_値 > l_得点[l_i])
                    {
                        l_得点[l_i] = l_値;
                        l_前[l_i] = l_j;
                    }
                }
            }

            List<int> l_順番 = [];
            for (var l_i = 0; l_i < l_数; l_i++)
            {
                if (l_得点[l_i] >= C_得点の下限)
                {
                    l_順番.Add(l_i);
                }
            }

            l_順番.Sort((x, y) => l_得点[y].CompareTo(l_得点[x]) is var l_比べ && l_比べ != 0 ? l_比べ : x.CompareTo(y));
            var l_使用済み = new bool[l_数];
            List<int> l_道 = [];
            foreach (var l_末尾 in l_順番)
            {
                if (l_使用済み[l_末尾])
                {
                    continue;
                }

                l_道.Clear();
                var l_位置 = l_末尾;
                while (l_位置 >= 0 && !l_使用済み[l_位置])
                {
                    l_道.Add(l_位置);
                    l_使用済み[l_位置] = true;
                    l_位置 = l_前[l_位置];
                }

                var l_この得点 = l_得点[l_末尾] - (l_位置 >= 0 ? l_得点[l_位置] : 0D);
                if (l_道.Count < 3 || l_この得点 < C_得点の下限)
                {
                    continue;
                }

                l_道.Reverse();
                p_結果.Add(new ReadMapping(p_リード番号, p_Is逆, p_リード長, [.. l_道.Select(x => l_対象群[x])], [.. l_道.Select(x => l_リード群[x])], l_この得点));
            }
        }

        #endregion
    }
}
