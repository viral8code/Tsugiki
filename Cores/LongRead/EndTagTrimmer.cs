using Tsugiki.Commons;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 組み上げた配列の端に残った、バーコードと PCR のプライマーの尾を落とす
    /// </summary>
    /// <remarks>
    /// ベースコーラーの切り残しがどのリードにも付いていると、分子の端の先にそのまま組み上がる。
    /// 決まった配列だけを目印にするので、ウイルスの端は削らない。
    /// </remarks>
    internal static class EndTagTrimmer
    {
        #region 定数

        /// <summary>
        /// 端から探す長さ
        /// </summary>
        private const int C_探す長さ = 200;

        /// <summary>
        /// ネイティブバーコードの外側の配列
        /// </summary>
        private const string C_バーコードの前 = "AAGGTTAA";

        /// <summary>
        /// ネイティブバーコードの内側の配列
        /// </summary>
        private const string C_バーコードの後 = "CAGCACCT";

        /// <summary>
        /// 前後の配列それぞれの、違う塩基の上限
        /// </summary>
        private const int C_前後の違いの上限 = 1;

        /// <summary>
        /// バーコードの長さ (24 塩基) の下限
        /// </summary>
        private const int C_バーコードの下限 = 21;

        /// <summary>
        /// バーコードの長さの上限
        /// </summary>
        private const int C_バーコードの上限 = 27;

        /// <summary>
        /// インフルエンザの分節を丸ごと増やすプライマーの尾の末尾
        /// </summary>
        private const string C_尾 = "CGCGCC";

        /// <summary>
        /// 尾と、続く共通の配列を合わせた、違う塩基の上限
        /// </summary>
        private const int C_尾の違いの上限 = 2;

        /// <summary>
        /// インフルエンザ A のどの分節の端にもある配列 (3' 端は逆相補)
        /// </summary>
        private static readonly string[] S_分節の端 = ["AGCAAAAGCAGG", "AGCGAAAGCAGG", "AGTAGAAACAAGG"];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 端の余分な配列を落とした配列
        /// </summary>
        /// <param name="p_配列群">組み上げた配列</param>
        /// <returns>順を保った配列 (落とす所がなければ元のまま)</returns>
        public static List<形を決めた配列> Get_端を落とした配列群(IReadOnlyList<形を決めた配列> p_配列群)
        {
            var l_範囲群 = p_配列群.Select((x, y) => Get_落とす長さ(x.A_配列, x.A_形, [.. p_配列群.Select(static z => z.A_少数側).Where(z => z?.A_親番号 == y + 1).Select(static z => z!.A_位置).OfType<int>()])).ToList();
            List<形を決めた配列> l_結果 = [];
            foreach (var (l_番号, l_配列) in p_配列群.Index())
            {
                var (l_左, l_右) = l_範囲群[l_番号];
                var l_直した = l_左 + l_右 == 0 ? l_配列 : l_配列 with { A_配列 = l_配列.A_配列[l_左..^l_右] };
                if (l_左 + l_右 > 0)
                {
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 配列 {l_番号 + 1} の端に残ったバーコードやプライマーの尾を除いた (左 {l_左:N0} bp、右 {l_右:N0} bp)"));
                }

                l_結果.Add(l_直した.A_少数側 is { A_親番号: { } l_親, A_位置: { } l_位置 } l_印
                    ? l_直した with { A_少数側 = l_印 with { A_位置 = l_位置 - l_範囲群[l_親 - 1].A_左 } }
                    : l_直した);
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 両端から落とす長さ
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_形">形</param>
        /// <param name="p_違いの位置群">この配列を親とする少数側の、違いの位置 (1 から)</param>
        /// <returns>左と右の長さ</returns>
        private static (int A_左, int A_右) Get_落とす長さ(string p_配列, 配列の形 p_形, int[] p_違いの位置群)
        {
            if (p_形 is 配列の形.環状 or 配列の形.末端反復 || p_配列.Length < 2 * C_探す長さ)
            {
                return (0, 0);
            }

            var l_左 = Get_端から落とす長さ(p_配列);
            var l_右 = Get_端から落とす長さ(LongSequence.Get_文字列(LongSequence.Get_逆相補(LongSequence.Get_符号列(p_配列))));
            return (p_違いの位置群.Any(x => x <= l_左) ? 0 : l_左, p_違いの位置群.Any(x => x > p_配列.Length - l_右) ? 0 : l_右);
        }

        /// <summary>
        /// 先頭から落とす長さ (何重にも重なって探す長さを超えることがあるので、なくなるまで繰り返す)
        /// </summary>
        /// <param name="p_配列">端から内側へ向けて読んだ配列</param>
        /// <returns>長さ (配列の半分まで)</returns>
        private static int Get_端から落とす長さ(string p_配列)
        {
            var l_長さ = 0;
            while (l_長さ + C_探す長さ <= p_配列.Length / 2 && Get_余分な長さ(p_配列.Substring(l_長さ, C_探す長さ)) is var l_次 && l_次 > 0)
            {
                l_長さ += l_次;
            }

            return l_長さ;
        }

        /// <summary>
        /// 端の先頭から、余分な配列の終わりまでの長さ
        /// </summary>
        /// <param name="p_端">端から内側へ向けて読んだ配列</param>
        /// <returns>長さ (なければ 0)</returns>
        private static int Get_余分な長さ(string p_端)
        {
            var l_長さ = 0;
            for (var l_位置 = 0; l_位置 < p_端.Length; l_位置++)
            {
                if (Is合う(p_端, l_位置, C_バーコードの前, C_前後の違いの上限))
                {
                    for (var l_幅 = C_バーコードの下限; l_幅 <= C_バーコードの上限; l_幅++)
                    {
                        var l_後 = l_位置 + C_バーコードの前.Length + l_幅;
                        l_長さ = Is合う(p_端, l_後, C_バーコードの後, C_前後の違いの上限) ? Math.Max(l_長さ, l_後 + C_バーコードの後.Length) : l_長さ;
                    }
                }

                l_長さ = S_分節の端.Any(x => Is合う(p_端, l_位置, C_尾 + x, C_尾の違いの上限)) ? Math.Max(l_長さ, l_位置 + C_尾.Length) : l_長さ;
            }

            return l_長さ;
        }

        /// <summary>
        /// 位置から始まる塩基が、決まった配列と合うか
        /// </summary>
        /// <param name="p_端">端の配列</param>
        /// <param name="p_位置">始まり</param>
        /// <param name="p_目印">決まった配列</param>
        /// <param name="p_違いの上限">違う塩基の上限</param>
        /// <returns>合えば true</returns>
        private static bool Is合う(string p_端, int p_位置, string p_目印, int p_違いの上限)
        {
            return p_位置 + p_目印.Length <= p_端.Length && p_目印.Index().Count(x => p_端[p_位置 + x.Index] != x.Item) <= p_違いの上限;
        }

        #endregion
    }
}
