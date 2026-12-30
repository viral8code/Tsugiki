using System.Runtime.InteropServices;
using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 本体が砕けた試料で、所ごとにいちばん多い塩基を続けた代表の配列を作る
    /// </summary>
    /// <remarks>
    /// 違いが数塩基おきにある混ざりものでは、どの型も潰さないと、配列が数百塩基までしか伸びない。
    /// 多い k-mer から、次に多い塩基を選びながら延ばすと、多数側だけの 1 本になる。
    /// 1 つの型がそのまま実在することは示せず、反復をまたぐと並びが入れ替わることもあるので、本体には混ぜず、本体が使えないほど短いときだけ別に出す。
    /// </remarks>
    internal static class RepresentativeAssembler
    {
        #region 定数

        /// <summary>
        /// 代表の配列の最短と、これ以上の本体があれば代表を作らない長さ (塩基)
        /// </summary>
        public const int C_最短 = 1_000;

        /// <summary>
        /// 数えるリードの量の目安 (塩基)
        /// </summary>
        public const long C_数える塩基数 = 20_000_000L;

        /// <summary>
        /// k の上限 (128 ビットに詰める)
        /// </summary>
        public const int C_kの上限 = 63;

        /// <summary>
        /// 延ばし始める k-mer の回数の下限
        /// </summary>
        public const int C_種の下限 = 20;

        /// <summary>
        /// 延ばし始める k-mer の、いちばん多い k-mer に対する割合の下限
        /// </summary>
        public const double C_種の割合 = 0.1;

        /// <summary>
        /// 延ばす先の k-mer の回数の下限
        /// </summary>
        public const int C_延ばす下限 = 5;

        /// <summary>
        /// 延ばす先の k-mer の、延ばし始めた k-mer に対する割合の下限
        /// </summary>
        public const double C_延ばす割合 = 0.01;

        /// <summary>
        /// 同じ所の別の型かを見る目印の長さ
        /// </summary>
        private const int C_似た所の目印 = 13;

        /// <summary>
        /// 同じ所の別の型かを見る区切りの長さ (塩基)
        /// </summary>
        private const int C_似た所の区切り = 100;

        /// <summary>
        /// 似ているとみる区切りに要る、同じ目印の数
        /// </summary>
        private const int C_似た所の目印の数 = 3;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 本体が砕けているときだけ、代表の配列を作る
        /// </summary>
        /// <param name="p_本体群">少数派と、残りのリードから組んだものを除いた配列</param>
        /// <param name="p_対群">元のリードの対を頭から読む手段 (2 回読む)</param>
        /// <param name="p_k長">組み上げの k 長</param>
        /// <returns>代表の配列と、延ばし始めた k-mer の回数 (長い順)。砕けていなければ空</returns>
        public static List<(string A_配列, int A_回数)> Get_代表群(IEnumerable<string> p_本体群, Func<IEnumerable<(string A_順, string A_逆)>> p_対群, int p_k長)
        {
            if (p_本体群.Any(static x => x.Length >= C_最短))
            {
                return [];
            }

            var l_k長 = Math.Min(p_k長, C_kの上限);
            var l_数 = Get_数(p_対群, l_k長);
            HashSet<UInt128> l_使った = new(KmerComparer.S_共通);
            List<(string A_配列, int A_回数)> l_代表群 = [];
            var l_種の下限 = Math.Max(C_種の下限, C_種の割合 * l_数.Values.DefaultIfEmpty(0).Max());
            foreach (var (l_値, l_回数) in l_数.Where(x => x.Value >= l_種の下限).OrderByDescending(static x => x.Value).ThenBy(static x => x.Key))
            {
                if (!l_使った.Add(l_値))
                {
                    continue;
                }

                var l_種 = Get_kmer(l_値, l_k長);
                var l_下限 = Math.Max(C_延ばす下限, C_延ばす割合 * l_回数);
                var l_後ろ = Get_延ばした塩基(l_種, l_k長, l_数, l_使った, l_下限);
                var l_前 = Get_延ばした塩基(new 両向きのkmer(l_種.A_逆, l_種.A_順), l_k長, l_数, l_使った, l_下限);
                if (l_前.Length + l_k長 + l_後ろ.Length >= C_最短)
                {
                    l_代表群.Add((Util.V_逆相補(l_前) + Get_文字列(l_種.A_順, l_k長) + l_後ろ, l_回数));
                }
            }

            // 少数側も同じように長く延びることがある。代表は所ごとに 1 本にするため、もっと長い代表と半分以上似ているものは出さない
            List<(string A_配列, int A_回数)> l_残す群 = [];
            HashSet<string> l_目印群 = new(StringComparer.Ordinal);
            foreach (var l_代表 in l_代表群.OrderByDescending(static x => x.A_配列.Length).ThenByDescending(static x => x.A_回数).ThenBy(static x => x.A_配列, StringComparer.Ordinal))
            {
                var l_区切り群 = l_代表.A_配列.Chunk(C_似た所の区切り).ToList();
                if (2 * l_区切り群.Count(x => Get_目印群(new string(x)).Count(l_目印群.Contains) >= C_似た所の目印の数) >= l_区切り群.Count)
                {
                    continue;
                }

                l_残す群.Add(l_代表);
                l_目印群.UnionWith(Get_目印群(l_代表.A_配列));
                l_目印群.UnionWith(Get_目印群(Util.V_逆相補(l_代表.A_配列)));
            }

            return l_残す群;
        }

        /// <summary>
        /// 代表の配列を、本体とは別のファイルに書き出す (1 本もなければファイルを作らない)
        /// </summary>
        /// <param name="p_代表群">代表の配列</param>
        /// <param name="p_ディレクトリ">出力先</param>
        public static void V_書き出す(IReadOnlyList<(string A_配列, int A_回数)> p_代表群, string p_ディレクトリ)
        {
            if (p_代表群.Count == 0)
            {
                return;
            }

            using var l_書き手 = new FastaWriter(Path.Combine(p_ディレクトリ, Consts.代表ファイル名));
            foreach (var (l_番号, (l_配列, _)) in p_代表群.Index())
            {
                l_書き手.V_書き込み(FormattableString.Invariant($"representative_{l_番号 + 1} length={l_配列.Length} representative=true"), l_配列);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 似た所を探す目印を、頭から順に返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>目印</returns>
        private static IEnumerable<string> Get_目印群(string p_配列)
        {
            return Enumerable.Range(0, Math.Max(0, p_配列.Length - C_似た所の目印 + 1)).Select(x => p_配列.Substring(x, C_似た所の目印));
        }

        /// <summary>
        /// リードを等間隔に取り、k-mer を数える
        /// </summary>
        /// <param name="p_対群">元のリードの対を頭から読む手段</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>k-mer (向きによらない値) → 回数</returns>
        private static Dictionary<UInt128, int> Get_数(Func<IEnumerable<(string A_順, string A_逆)>> p_対群, int p_k長)
        {
            var l_間隔 = Math.Max(1L, (p_対群().Sum(static x => (long)x.A_順.Length + x.A_逆.Length) + C_数える塩基数 - 1L) / C_数える塩基数);
            Dictionary<UInt128, int> l_数 = new(KmerComparer.S_共通);
            foreach (var (l_番, l_対) in p_対群().Index())
            {
                if (l_番 % l_間隔 == 0L)
                {
                    V_数える(l_対.A_順, p_k長, l_数);
                    V_数える(l_対.A_逆, p_k長, l_数);
                }
            }

            return l_数;
        }

        /// <summary>
        /// 1 本のリードの k-mer を数に足す (A・C・G・T のほかの文字をまたぐものは除く)
        /// </summary>
        /// <param name="p_リード">リード</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_数">k-mer → 回数 (ここに足す)</param>
        private static void V_数える(string p_リード, int p_k長, Dictionary<UInt128, int> p_数)
        {
            var l_今 = default(両向きのkmer);
            var l_続いた数 = 0;
            foreach (var l_文字 in p_リード)
            {
                var l_ID = Util.Get_塩基ID(l_文字);
                if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    l_続いた数 = 0;
                    continue;
                }

                l_今 = l_今.Get_次(l_ID - Consts.塩基ID.A, p_k長);
                if (++l_続いた数 >= p_k長)
                {
                    CollectionsMarshal.GetValueRefOrAddDefault(p_数, l_今.A_正規, out _)++;
                }
            }
        }

        /// <summary>
        /// 次の k-mer がいちばん多い塩基を選びながら延ばす (下限に届かないか、使った k-mer に当たれば止まる)
        /// </summary>
        /// <param name="p_種">延ばし始める k-mer</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_数">k-mer → 回数</param>
        /// <param name="p_使った">使った k-mer (ここに足す)</param>
        /// <param name="p_下限">回数の下限</param>
        /// <returns>延ばした塩基</returns>
        private static string Get_延ばした塩基(両向きのkmer p_種, int p_k長, Dictionary<UInt128, int> p_数, HashSet<UInt128> p_使った, double p_下限)
        {
            var l_塩基群 = new System.Text.StringBuilder();
            var l_今 = p_種;
            while (true)
            {
                var (l_次, l_回数) = Enumerable.Range(0, 4).Select(x => l_今.Get_次(x, p_k長)).Select(x => (A_次: x, A_回数: p_数.GetValueOrDefault(x.A_正規))).MaxBy(static x => x.A_回数);
                if (l_回数 < p_下限 || !p_使った.Add(l_次.A_正規))
                {
                    return l_塩基群.ToString();
                }

                _ = l_塩基群.Append("ACGT"[l_次.A_末尾]);
                l_今 = l_次;
            }
        }

        /// <summary>
        /// 詰めた値から、両向きの k-mer を作る
        /// </summary>
        /// <param name="p_値">k-mer の値</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>両向きの k-mer</returns>
        private static 両向きのkmer Get_kmer(UInt128 p_値, int p_k長)
        {
            var l_今 = default(両向きのkmer);
            for (var l_位置 = p_k長 - 1; l_位置 >= 0; l_位置--)
            {
                l_今 = l_今.Get_次((int)((p_値 >> (2 * l_位置)) & 3), p_k長);
            }

            return l_今;
        }

        /// <summary>
        /// 詰めた値を塩基の文字列に戻す
        /// </summary>
        /// <param name="p_値">k-mer の値</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>塩基の文字列</returns>
        private static string Get_文字列(UInt128 p_値, int p_k長)
        {
            return string.Create(p_k長, p_値, static (x, y) =>
            {
                for (var l_位置 = x.Length - 1; l_位置 >= 0; l_位置--)
                {
                    x[l_位置] = "ACGT"[(int)(y & 3)];
                    y >>= 2;
                }
            });
        }

        #endregion
    }
}
