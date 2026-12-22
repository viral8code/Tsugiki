using Tsugiki.Models.LongRead;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Commons;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 近い株が混ざったリードを、同じリードに乗る違いの連鎖で 2 つの株に分ける
    /// </summary>
    /// <remarks>
    /// 株が半々に近いと、区間ごとの多数決は株を行き来して、どの株にもない配列を作る。
    /// 両鎖に出る 1 塩基の違いを候補にし、同じリードの上で別の候補と揃って出るものだけを本物の違いとみて (読み誤りは離れた位置どうしで揃わない)、
    /// 揃い方で繋がる候補を 1 つのブロックにまとめ、ブロックごとにリードを 2 つの側に分ける。
    /// </remarks>
    internal static class StrainPhaser
    {
        #region 定数

        /// <summary>
        /// 違いの候補にする、少ない方の塩基の割合の下限 (多い方との 2 つに対して)
        /// </summary>
        private const double C_少ない塩基の割合の下限 = 0.15D;

        /// <summary>
        /// 違いの候補にする、鎖ごとの少ない方の塩基の割合の下限
        /// </summary>
        private const double C_鎖ごとの割合の下限 = 0.07D;

        /// <summary>
        /// 違いの候補にする、鎖ごとの少ない方の塩基の数の下限
        /// </summary>
        private const int C_鎖ごとの数の下限 = 3;

        /// <summary>
        /// 連鎖を見る 2 つの候補の距離の下限 (近い列は並べ方のずれで揃うことがある)
        /// </summary>
        private const int C_連鎖の距離の下限 = 50;

        /// <summary>
        /// 1 つの候補と連鎖を比べる、後ろの候補の数
        /// </summary>
        private const int C_比べる相手の数 = 60;

        /// <summary>
        /// 連鎖を認めるのに要る、揃った 2 通りの組み合わせそれぞれのリードの数
        /// </summary>
        private const int C_組のリードの下限 = 4;

        /// <summary>
        /// 連鎖を認めるのに要る、片方の塩基を読んだリードのうち、もう片方も同じ側を読む割合
        /// </summary>
        private const double C_揃いの割合の下限 = 0.75D;

        /// <summary>
        /// ブロックの側に入れるのに要る、そのリードが読んだ違いのうち片側に寄る割合 (差の割合)
        /// </summary>
        private const double C_寄りの下限 = 0.3D;

        /// <summary>
        /// ブロックを認めるのに要る、少ない側のリードの数
        /// </summary>
        private const int C_少ない側のリードの下限 = 10;

        /// <summary>
        /// 側を決め直す回数
        /// </summary>
        private const int C_決め直しの回数 = 3;

        /// <summary>
        /// 長さがこれに満たない配列は調べない
        /// </summary>
        private const int C_配列の長さの下限 = 1000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列ごとに、リードを 2 つの側に分けられるブロックを返す
        /// </summary>
        /// <remarks>
        /// リードの同じ部分は、いちばんよく当たる配列だけで数える (似た区間を持つ別の配列のリードを、違う株と取り違えないように)。
        /// 配列の継ぎ目を跨ぐリードは両方の配列で数え、2 つの配列で側の選び方を揃える手掛かりにする。混入を疑う配列は調べない。
        /// </remarks>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列群">組み上げた配列</param>
        /// <returns>ブロック (配列の順、位置の順)</returns>
        public static List<違いのブロック> Get_ブロック群(LongReadSet p_集まり, IReadOnlyList<形を決めた配列> p_配列群)
        {
            var l_対象群 = new byte[p_配列群.Count][];
            var l_当たり群 = new List<ReadMapping>[p_配列群.Count][];
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                l_対象群[l_番号] = LongReadAssembler.Get_当てる対象(LongSequence.Get_符号列(p_配列群[l_番号].A_配列), p_配列群[l_番号].A_形 == 配列の形.環状);
                l_当たり群[l_番号] = p_集まり.Get_当たり群(l_対象群[l_番号]);
            }

            var l_使う = Enumerable.Range(0, p_配列群.Count).Select(static _ => new List<ReadMapping>()).ToArray();
            for (var l_リード = 0; l_リード < p_集まり.A_リード群.Count; l_リード++)
            {
                List<(int A_配列, ReadMapping A_当たり)> l_候補 = [];
                for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
                {
                    l_候補.AddRange(l_当たり群[l_番号][l_リード].Select(x => (l_番号, x)));
                }

                List<ReadMapping> l_取った = [];
                foreach (var (l_番号, l_当たり) in l_候補.OrderByDescending(static x => x.A_当たり.A_得点).ThenBy(static x => x.A_配列))
                {
                    if (LongReadAssembler.Is重ならない(l_当たり, l_取った))
                    {
                        l_取った.Add(l_当たり);
                        l_使う[l_番号].Add(l_当たり);
                    }
                }
            }

            List<違いのブロック> l_結果 = [];
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                if (p_配列群[l_番号].A_配列.Length >= C_配列の長さの下限 && p_配列群[l_番号].A_混入 is not { A_Is混入の疑い: true })
                {
                    l_結果.AddRange(Get_配列のブロック群(p_集まり, l_番号, l_対象群[l_番号], p_配列群[l_番号].A_配列.Length, l_使う[l_番号]));
                }
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 つの配列のブロックを探す
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_番号">配列の番号</param>
        /// <param name="p_対象">当てる対象 (環は先頭を末尾に足したもの)</param>
        /// <param name="p_長さ">配列の長さ</param>
        /// <param name="p_当たり群">この配列で数える当たり</param>
        /// <returns>ブロック</returns>
        private static List<違いのブロック> Get_配列のブロック群(LongReadSet p_集まり, int p_番号, byte[] p_対象, int p_長さ, List<ReadMapping> p_当たり群)
        {
            var l_並び群 = new (byte[] A_リード, BaseAlignment A_並び)[p_当たり群.Count];
            _ = Parallel.For(0, p_当たり群.Count, x =>
            {
                var l_リード = p_集まり.Get_向きを揃えたリード(p_当たり群[x]);
                l_並び群[x] = (l_リード, ReadAligner.Get_整列(p_対象, l_リード, p_当たり群[x]));
            });

            var (l_位置群, l_多い塩基, l_少ない塩基) = Get_候補(l_並び群, p_当たり群, p_長さ);
            if (l_位置群.Length < 2)
            {
                return [];
            }

            // リードごとの、読んだ候補とその側 (0 は多い塩基、1 は少ない塩基)
            var l_候補番号 = new int[p_長さ];
            Array.Fill(l_候補番号, -1);
            for (var l_番 = 0; l_番 < l_位置群.Length; l_番++)
            {
                l_候補番号[l_位置群[l_番]] = l_番;
            }

            SortedDictionary<int, SortedDictionary<int, int>> l_読み = [];
            for (var l_番 = 0; l_番 < l_並び群.Length; l_番++)
            {
                var (l_リード, l_並び) = l_並び群[l_番];
                for (var l_列 = 0; l_列 + 1 < l_並び.A_位置群.Length; l_列++)
                {
                    var l_候補 = l_候補番号[(l_並び.A_対象開始 + l_列) % p_長さ];
                    var l_始まり = l_並び.A_位置群[l_列];
                    if (l_候補 < 0 || l_並び.A_位置群[l_列 + 1] == l_始まり)
                    {
                        continue;
                    }

                    var l_塩基 = l_リード[l_始まり];
                    if (l_塩基 != l_多い塩基[l_候補] && l_塩基 != l_少ない塩基[l_候補])
                    {
                        continue;
                    }

                    var l_番号 = p_当たり群[l_番].A_リード;
                    if (!l_読み.TryGetValue(l_番号, out var l_一覧))
                    {
                        l_読み[l_番号] = l_一覧 = [];
                    }

                    l_一覧[l_候補] = l_塩基 == l_多い塩基[l_候補] ? 0 : 1;
                }
            }

            var (l_親, l_ずれ) = Get_連鎖(l_読み.Values, l_位置群);
            List<違いのブロック> l_結果 = [];
            foreach (var l_仲間 in Enumerable.Range(0, l_位置群.Length).GroupBy(x => Get_根(l_親, l_ずれ, x).A_根).Where(static x => x.Count() >= 2).OrderBy(static x => x.Min()))
            {
                var l_相 = l_仲間.ToDictionary(static x => x, x => Get_根(l_親, l_ずれ, x).A_ずれ);
                var l_票 = Get_票(l_読み, l_相);
                var l_片 = l_票.Count(static x => x.A_差 > 0);
                var l_他片 = l_票.Count(static x => x.A_差 < 0);
                if (Math.Min(l_片, l_他片) < C_少ない側のリードの下限 || Math.Min(l_片, l_他片) < C_少ない塩基の割合の下限 * (l_片 + l_他片))
                {
                    continue;
                }

                // 配列の塩基に合う方を親の側 (差が正) にする
                var l_合う数 = 0;
                foreach (var (l_候補, l_側) in l_相)
                {
                    var l_位置 = l_位置群[l_候補];
                    var l_親の塩基 = l_側 == 0 ? l_多い塩基[l_候補] : l_少ない塩基[l_候補];
                    var l_他の塩基 = l_側 == 0 ? l_少ない塩基[l_候補] : l_多い塩基[l_候補];
                    l_合う数 += p_対象[l_位置] == l_親の塩基 ? 1 : p_対象[l_位置] == l_他の塩基 ? -1 : 0;
                }

                if (l_合う数 < 0)
                {
                    l_票 = [.. l_票.Select(static x => (x.A_リード, -x.A_差))];
                    (l_片, l_他片) = (l_他片, l_片);
                }

                Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 配列 {p_番号 + 1} の違いのブロック: {l_相.Count} か所 ({string.Join(", ", l_相.Keys.Select(x => l_位置群[x]).Order().Take(5))}…)、リード {l_片:N0} 本と {l_他片:N0} 本"));
                l_結果.Add(new 違いのブロック(p_番号, [.. l_相.Keys.Select(x => l_位置群[x]).Order()], l_票, l_片, l_他片));
            }

            return l_結果;
        }

        /// <summary>
        /// 両鎖に 2 種類の塩基が出る列を、違いの候補にする
        /// </summary>
        /// <param name="p_並び群">向きを揃えたリードと並び</param>
        /// <param name="p_当たり群">当たり</param>
        /// <param name="p_長さ">配列の長さ</param>
        /// <returns>候補の位置と、多い塩基と少ない塩基</returns>
        private static (int[] A_位置群, byte[] A_多い塩基, byte[] A_少ない塩基) Get_候補((byte[] A_リード, BaseAlignment A_並び)[] p_並び群, List<ReadMapping> p_当たり群, int p_長さ)
        {
            const int C_塩基の種類 = 4;
            var l_数 = new int[p_長さ * 2 * C_塩基の種類];
            for (var l_番 = 0; l_番 < p_並び群.Length; l_番++)
            {
                var (l_リード, l_並び) = p_並び群[l_番];
                var l_鎖 = p_当たり群[l_番].A_Is逆 ? C_塩基の種類 : 0;
                for (var l_列 = 0; l_列 + 1 < l_並び.A_位置群.Length; l_列++)
                {
                    var l_始まり = l_並び.A_位置群[l_列];
                    if (l_並び.A_位置群[l_列 + 1] != l_始まり)
                    {
                        l_数[((l_並び.A_対象開始 + l_列) % p_長さ * 2 * C_塩基の種類) + l_鎖 + l_リード[l_始まり]]++;
                    }
                }
            }

            List<int> l_位置群 = [];
            List<byte> l_多い = [];
            List<byte> l_少ない = [];
            Span<int> l_合計 = stackalloc int[C_塩基の種類];
            for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
            {
                var l_順 = l_数.AsSpan(l_位置 * 2 * C_塩基の種類, C_塩基の種類);
                var l_逆 = l_数.AsSpan((l_位置 * 2 * C_塩基の種類) + C_塩基の種類, C_塩基の種類);
                var l_一 = 0;
                for (var l_塩基 = 0; l_塩基 < C_塩基の種類; l_塩基++)
                {
                    l_合計[l_塩基] = l_順[l_塩基] + l_逆[l_塩基];
                    l_一 = l_合計[l_塩基] > l_合計[l_一] ? l_塩基 : l_一;
                }

                var l_二 = l_一 == 0 ? 1 : 0;
                for (var l_塩基 = 0; l_塩基 < C_塩基の種類; l_塩基++)
                {
                    l_二 = l_塩基 != l_一 && l_合計[l_塩基] > l_合計[l_二] ? l_塩基 : l_二;
                }

                if (l_合計[l_二] >= C_少ない塩基の割合の下限 * (l_合計[l_一] + l_合計[l_二])
                    && Is鎖の中にある(l_順[l_二], l_順[l_一])
                    && Is鎖の中にある(l_逆[l_二], l_逆[l_一]))
                {
                    l_位置群.Add(l_位置);
                    l_多い.Add((byte)l_一);
                    l_少ない.Add((byte)l_二);
                }
            }

            return ([.. l_位置群], [.. l_多い], [.. l_少ない]);
        }

        /// <summary>
        /// 1 つの鎖に、少ない方の塩基が読み誤りより多く出るか
        /// </summary>
        /// <param name="p_少ない">少ない方の塩基の数</param>
        /// <param name="p_多い">多い方の塩基の数</param>
        /// <returns>数と割合が下限以上なら真</returns>
        private static bool Is鎖の中にある(int p_少ない, int p_多い)
        {
            return p_少ない >= C_鎖ごとの数の下限 && p_少ない >= C_鎖ごとの割合の下限 * (p_少ない + p_多い);
        }

        /// <summary>
        /// 同じリードの上で揃って出る候補どうしを、揃い方 (同じ側か反対の側か) を付けて繋ぐ
        /// </summary>
        /// <param name="p_読み">リードごとの、読んだ候補とその側</param>
        /// <param name="p_位置群">候補の位置</param>
        /// <returns>繋がりの親と、親に対する側のずれ</returns>
        private static (int[] A_親, int[] A_ずれ) Get_連鎖(IEnumerable<SortedDictionary<int, int>> p_読み, int[] p_位置群)
        {
            var l_数 = new int[p_位置群.Length * C_比べる相手の数 * 4];
            foreach (var l_一覧 in p_読み)
            {
                var l_並べた = l_一覧.ToArray();
                for (var l_a = 0; l_a < l_並べた.Length; l_a++)
                {
                    for (var l_b = l_a + 1; l_b < l_並べた.Length && l_並べた[l_b].Key - l_並べた[l_a].Key <= C_比べる相手の数; l_b++)
                    {
                        var l_相手 = l_並べた[l_b].Key - l_並べた[l_a].Key - 1;
                        l_数[(((l_並べた[l_a].Key * C_比べる相手の数) + l_相手) * 4) + (l_並べた[l_a].Value * 2) + l_並べた[l_b].Value]++;
                    }
                }
            }

            List<(int A_支持, int A_a, int A_b, int A_ずれ)> l_辺 = [];
            for (var l_a = 0; l_a < p_位置群.Length; l_a++)
            {
                for (var l_相手 = 0; l_相手 < C_比べる相手の数 && l_a + 1 + l_相手 < p_位置群.Length; l_相手++)
                {
                    var l_b = l_a + 1 + l_相手;
                    if (p_位置群[l_b] - p_位置群[l_a] < C_連鎖の距離の下限)
                    {
                        continue;
                    }

                    var l_組 = l_数.AsSpan(((l_a * C_比べる相手の数) + l_相手) * 4, 4);
                    var l_ずれ = l_組[0] + l_組[3] >= l_組[1] + l_組[2] ? 0 : 1;
                    // ずれが 1 なら b の側を入れ替えて、揃った組を 00 と 11 にする
                    var (l_00, l_01, l_10, l_11) = (l_組[l_ずれ], l_組[1 - l_ずれ], l_組[2 + l_ずれ], l_組[3 - l_ずれ]);
                    if (l_00 >= C_組のリードの下限 && l_11 >= C_組のリードの下限
                        && l_00 >= C_揃いの割合の下限 * (l_00 + l_01) && l_00 >= C_揃いの割合の下限 * (l_00 + l_10)
                        && l_11 >= C_揃いの割合の下限 * (l_11 + l_10) && l_11 >= C_揃いの割合の下限 * (l_11 + l_01))
                    {
                        l_辺.Add((l_00 + l_11 - l_01 - l_10, l_a, l_b, l_ずれ));
                    }
                }
            }

            var l_親 = Enumerable.Range(0, p_位置群.Length).ToArray();
            var l_親とのずれ = new int[p_位置群.Length];
            foreach (var (_, l_a, l_b, l_ずれ) in l_辺.OrderByDescending(static x => x.A_支持).ThenBy(static x => x.A_a).ThenBy(static x => x.A_b))
            {
                var (l_根a, l_ずれa) = Get_根(l_親, l_親とのずれ, l_a);
                var (l_根b, l_ずれb) = Get_根(l_親, l_親とのずれ, l_b);
                if (l_根a != l_根b)
                {
                    l_親[l_根b] = l_根a;
                    l_親とのずれ[l_根b] = l_ずれa ^ l_ずれb ^ l_ずれ;
                }
            }

            return (l_親, l_親とのずれ);
        }

        /// <summary>
        /// 繋がりの根と、根に対する側のずれ
        /// </summary>
        /// <param name="p_親">繋がりの親</param>
        /// <param name="p_ずれ">親に対する側のずれ</param>
        /// <param name="p_番">候補の番号</param>
        /// <returns>根と、根に対するずれ</returns>
        private static (int A_根, int A_ずれ) Get_根(int[] p_親, int[] p_ずれ, int p_番)
        {
            var l_ずれ = 0;
            var l_番 = p_番;
            while (p_親[l_番] != l_番)
            {
                l_ずれ ^= p_ずれ[l_番];
                l_番 = p_親[l_番];
            }

            return (l_番, l_ずれ);
        }

        /// <summary>
        /// ブロックの違いでリードを側に分け、分けたリードで違いの側を決め直すのを繰り返す
        /// </summary>
        /// <param name="p_読み">リードごとの、読んだ候補とその側</param>
        /// <param name="p_相">ブロックの候補ごとの、片方の側が読む塩基 (0 は多い塩基)。決め直して書き換える</param>
        /// <returns>側の寄ったリードの番号と差 (正と負が 2 つの側)</returns>
        private static List<(int A_リード, int A_差)> Get_票(SortedDictionary<int, SortedDictionary<int, int>> p_読み, Dictionary<int, int> p_相)
        {
            List<(int A_リード, int A_差)> l_票 = [];
            for (var l_回 = 0; l_回 < C_決め直しの回数; l_回++)
            {
                l_票.Clear();
                var l_一致 = p_相.Keys.ToDictionary(static x => x, static _ => 0);
                foreach (var (l_リード, l_一覧) in p_読み)
                {
                    var l_差 = 0;
                    var l_数 = 0;
                    foreach (var (l_候補, l_側) in l_一覧)
                    {
                        if (p_相.TryGetValue(l_候補, out var l_相))
                        {
                            l_差 += l_側 == l_相 ? 1 : -1;
                            l_数++;
                        }
                    }

                    if (l_数 == 0 || Math.Abs(l_差) < C_寄りの下限 * l_数)
                    {
                        continue;
                    }

                    l_票.Add((l_リード, l_差));
                    foreach (var (l_候補, l_側) in l_一覧)
                    {
                        if (p_相.TryGetValue(l_候補, out var l_相))
                        {
                            l_一致[l_候補] += (l_側 == l_相) == (l_差 > 0) ? 1 : -1;
                        }
                    }
                }

                var l_直す = l_一致.Where(static x => x.Value < 0).Select(static x => x.Key).ToList();
                if (l_直す.Count == 0)
                {
                    break;
                }

                foreach (var l_候補 in l_直す)
                {
                    p_相[l_候補] ^= 1;
                }
            }

            return l_票;
        }

        #endregion
    }
}
