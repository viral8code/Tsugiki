using Tsugiki.Commons;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 読み誤りが作る短い行き止まりの枝 (先端) を信頼できる k-mer 集合から取り除き、unitig を組み直す
    /// </summary>
    /// <remarks>
    /// リードの端に近い読み誤りは、正しい道から 1 塩基だけずれて、そのままリードの端で途切れる枝を作る。
    /// 枝は高々 k 個の k-mer (2k-1 塩基) で、深さは正しい道より低い。枝が残ると、正しい道が分岐点で切れる。
    /// 次の 3 つをすべて満たす枝だけを刈る。
    /// - 片方の端が行き止まりで、もう片方が分岐点につながり、長さが 2k-1 塩基以下
    /// - 深さ (中央値) が、分岐点の向こうで最も深い道の深さの C_深さの比 倍以下
    /// - 分岐点から先の塩基が、その道と C_許す食い違い数 か所以内しか違わない (同じ配列の誤った写しであること)
    /// 3 つ目で、アダプターや折り返しのような別の配列の枝は残る。
    /// k-mer を消すだけで辺は足さないので、別々の場所を繋ぐ誤結合は生まれない。
    /// </remarks>
    internal static class TipClipper
    {
        #region 定数

        /// <summary>
        /// 刈る枝の深さの上限 (分岐点の向こうで最も深い道に対する比)
        /// </summary>
        public const double C_深さの比 = 0.5D;

        /// <summary>
        /// 分岐点から先が C_配列を問わない延び 以下の枝を刈る深さの上限 (分岐点の向こうで最も深い道に対する比)
        /// </summary>
        /// <remarks>
        /// GGC の後などで決まって起きる読み誤りは片方の鎖のリードにだけ出て、誤りの枝が本道の深さの半分を超え、
        /// 本道の分岐点の近くはその分だけ浅くなる。数塩基で行き止まる枝は別の配列としての意味を持たないので、本道より浅ければ刈る。
        /// </remarks>
        public const double C_短い延びの深さの比 = 0.8D;

        /// <summary>
        /// 刈る枝が、分岐点の向こうの道と違ってよい塩基の数
        /// </summary>
        public const int C_許す食い違い数 = 2;

        /// <summary>
        /// 分岐点から先の長さがこれ以下の枝は、配列を問わずに刈る (数塩基では別の配列としての意味を持たない)
        /// </summary>
        public const int C_配列を問わない延び = 10;

        /// <summary>
        /// 刈って組み直す回数の上限 (枝の枝を順に刈る)
        /// </summary>
        public const int C_最大の回数 = 10;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 短い行き止まりの枝を刈りながら unitig を組み上げる
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合 (刈った k-mer はここから消える)</param>
        /// <returns>枝を刈った後の unitig 群 (序数順)</returns>
        public static List<string> Get_先端を刈ったunitig群(TrustedKmerIndex p_索引)
        {
            var l_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
            var l_刈った数 = 0;
            var l_見送った数 = 0;
            var l_回数 = 0;
            while (l_回数 < C_最大の回数)
            {
                var (l_刈る枝, l_見送り) = Get_刈る枝(l_unitig群, p_索引);
                l_見送った数 = l_見送り;
                if (l_刈る枝.Count == 0)
                {
                    break;
                }

                foreach (var l_枝 in l_刈る枝)
                {
                    V_除去_枝(p_索引, l_枝);
                }

                l_刈った数 += l_刈る枝.Count;
                l_回数++;
                l_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
            }

            Logger.V_出力(メッセージID.先端を刈った, l_刈った数, l_回数, l_見送った数);
            return l_unitig群;
        }

        /// <summary>
        /// 刈る枝を選ぶ (索引は変えない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>刈る枝 (分岐点から外へ向かう向き) と、形と深さは合うが配列が道と合わず残した枝の数</returns>
        public static (List<string> A_刈る枝, int A_見送った数) Get_刈る枝(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_始まり = Get_始まりの表(p_unitig群, l_k長);
            HashSet<string> l_刈る枝 = new(StringComparer.Ordinal);
            var l_見送った数 = 0;
            foreach (var l_unitig in p_unitig群)
            {
                if (l_unitig.Length > (2 * l_k長) - 1 || CircularGenomeResolver.Is環に閉じる(l_unitig, l_k長))
                {
                    continue;
                }

                foreach (var l_枝 in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    var l_Is行き止まり = Get_続き(l_始まり, l_枝, l_k長).Count == 0;
                    var l_Isつながる = Get_続き(l_始まり, Util.V_逆相補(l_枝), l_k長).Count > 0;
                    if (!l_Is行き止まり || !l_Isつながる)
                    {
                        continue;
                    }

                    var l_道 = Get_最も深い道(l_始まり, l_枝, p_索引);
                    var l_延び = l_枝.Length - (l_k長 - 1);
                    var l_比 = l_延び <= C_配列を問わない延び ? C_短い延びの深さの比 : C_深さの比;
                    if (l_道 is null || Get_深さ(p_索引, l_枝, l_枝.Length) > l_比 * Get_深さ(p_索引, l_道, (2 * l_k長) - 1))
                    {
                        break;
                    }

                    var l_延ばした道 = Get_延ばした道(l_始まり, l_道, l_枝.Length, l_k長);
                    if (l_延び <= C_配列を問わない延び || (l_延ばした道.Length >= l_枝.Length && Get_食い違い数(l_枝, l_延ばした道, l_k長) <= C_許す食い違い数))
                    {
                        _ = l_刈る枝.Add(l_枝);
                    }
                    else
                    {
                        l_見送った数++;
                    }

                    break;
                }
            }

            return ([.. l_刈る枝.Order(StringComparer.Ordinal)], l_見送った数);
        }

        /// <summary>
        /// k-mer から外へ向かって辿り、分岐も合流もなく k 個の k-mer 以内で行き止まるか (環の継ぎ目に付いた誤りの枝か)
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_最初のkmer">枝の最初の k-mer (外へ向かう向き)</param>
        /// <returns>短い行き止まりなら真</returns>
        public static bool Is短い行き止まり(TrustedKmerIndex p_索引, byte[] p_最初のkmer)
        {
            var l_k長 = p_索引.A_k長;
            var l_現在 = (byte[])p_最初のkmer.Clone();
            var l_候補 = new byte[l_k長];
            for (var l_個数 = 1; ; l_個数++)
            {
                byte[]? l_次 = null;
                var l_次の数 = 0;
                for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
                {
                    l_現在.AsSpan(1).CopyTo(l_候補);
                    l_候補[^1] = l_塩基;
                    if (p_索引.Haskmer(l_候補))
                    {
                        l_次の数++;
                        l_次 = (byte[])l_候補.Clone();
                    }
                }

                if (l_次の数 == 0)
                {
                    return true;
                }

                if (l_次の数 > 1 || l_個数 >= l_k長 || p_索引.Get_入次数(l_次!) != 1)
                {
                    return false;
                }

                l_現在 = l_次!;
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 始まりの k-1 塩基から、その塩基で始まる向きの unitig を引く表を作る
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>始まりの k-1 塩基 → その向きの unitig</returns>
        private static Dictionary<string, List<string>> Get_始まりの表(IReadOnlyList<string> p_unitig群, int p_k長)
        {
            var l_表 = new Dictionary<string, List<string>>(StringComparer.Ordinal);
            foreach (var l_unitig in p_unitig群)
            {
                foreach (var l_向き in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    var l_鍵 = l_向き[..(p_k長 - 1)];
                    if (!l_表.TryGetValue(l_鍵, out var l_一覧))
                    {
                        l_一覧 = [];
                        l_表[l_鍵] = l_一覧;
                    }

                    if (!l_一覧.Contains(l_向き))
                    {
                        l_一覧.Add(l_向き);
                    }
                }
            }

            return l_表;
        }

        /// <summary>
        /// 向きのついた unitig の末尾から続く unitig
        /// </summary>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_配列">向きのついた unitig</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>続く unitig (その向き)</returns>
        private static List<string> Get_続き(Dictionary<string, List<string>> p_始まり, string p_配列, int p_k長)
        {
            return p_始まり.TryGetValue(p_配列[^(p_k長 - 1)..], out var l_一覧) ? l_一覧 : [];
        }

        /// <summary>
        /// 枝と同じ分岐点から出る、枝以外で最も深い道
        /// </summary>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_枝">分岐点から外へ向かう枝</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>最も深い道、なければ null</returns>
        private static string? Get_最も深い道(Dictionary<string, List<string>> p_始まり, string p_枝, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            string? l_最良 = null;
            var l_最良の深さ = -1D;
            foreach (var l_道 in p_始まり.GetValueOrDefault(p_枝[..(l_k長 - 1)], []))
            {
                if (string.Equals(l_道, p_枝, StringComparison.Ordinal))
                {
                    continue;
                }

                var l_深さ = Get_深さ(p_索引, l_道, (2 * l_k長) - 1);
                if (l_深さ > l_最良の深さ)
                {
                    l_最良 = l_道;
                    l_最良の深さ = l_深さ;
                }
            }

            return l_最良;
        }

        /// <summary>
        /// 道を、分岐のない続きを足して枝の長さまで延ばす
        /// </summary>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_道">分岐点から出る道</param>
        /// <param name="p_長さ">延ばしたい長さ</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>延ばした道 (続きが分かれるか尽きれば、そこまで)</returns>
        private static string Get_延ばした道(Dictionary<string, List<string>> p_始まり, string p_道, int p_長さ, int p_k長)
        {
            var l_道 = p_道;
            for (var l_回 = 0; l_道.Length < p_長さ && l_回 < p_長さ; l_回++)
            {
                var l_続き = Get_続き(p_始まり, l_道, p_k長);
                if (l_続き.Count != 1)
                {
                    break;
                }

                l_道 += l_続き[0][(p_k長 - 1)..];
            }

            return l_道;
        }

        /// <summary>
        /// 分岐点から先 (先頭の k-1 塩基より後) の、短いほうの長さでの食い違いの数
        /// </summary>
        /// <param name="p_枝">枝</param>
        /// <param name="p_道">道</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>食い違いの数</returns>
        public static int Get_食い違い数(string p_枝, string p_道, int p_k長)
        {
            var l_長さ = Math.Min(p_枝.Length, p_道.Length);
            var l_数 = 0;
            for (var l_位置 = p_k長 - 1; l_位置 < l_長さ; l_位置++)
            {
                if (p_枝[l_位置] != p_道[l_位置])
                {
                    l_数++;
                }
            }

            return l_数;
        }

        /// <summary>
        /// 配列の先頭から指定の長さまでにある k-mer の出現回数の中央値
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_配列">配列</param>
        /// <param name="p_長さ">見る長さ (配列より長ければ配列全体)</param>
        /// <returns>中央値</returns>
        private static double Get_深さ(TrustedKmerIndex p_索引, string p_配列, int p_長さ)
        {
            var l_k長 = p_索引.A_k長;
            var l_塩基列 = Util.V_変換_塩基列(p_配列[..Math.Min(p_長さ, p_配列.Length)]);
            var l_回数 = new List<ulong>();
            for (var l_位置 = 0; l_位置 + l_k長 <= l_塩基列.Length; l_位置++)
            {
                l_回数.Add(p_索引.Get_カバレッジ(l_塩基列.AsSpan(l_位置, l_k長)));
            }

            if (l_回数.Count == 0)
            {
                return 0D;
            }

            l_回数.Sort();
            return l_回数[l_回数.Count / 2];
        }

        /// <summary>
        /// 枝の k-mer をすべて信頼できる k-mer 集合から消す
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_枝">枝</param>
        private static void V_除去_枝(TrustedKmerIndex p_索引, string p_枝)
        {
            var l_k長 = p_索引.A_k長;
            var l_塩基列 = Util.V_変換_塩基列(p_枝);
            for (var l_位置 = 0; l_位置 + l_k長 <= l_塩基列.Length; l_位置++)
            {
                p_索引.V_除去(l_塩基列.AsSpan(l_位置, l_k長));
            }
        }

        #endregion
    }
}
