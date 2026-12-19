using Tsugiki.Commons;
using Tsugiki.Models.Foundation;

namespace Tsugiki.IO
{
    /// <summary>
    /// リードの先頭の塩基の癖から、Tn5 (Nextera) で作ったライブラリかを見分ける
    /// </summary>
    /// <remarks>
    /// Tn5 は DNA を切ってアダプターを付けるときに好む配列があり、リードの先頭 9 塩基に GTTTTAAAC に近い癖が残る。
    /// このライブラリでは分子の端を含む断片が残りにくく、線状のゲノムの端にリードの始まりが積み上がらない。
    /// そのため「環に閉じて積み上がりがない」ことは環状の根拠にならず、長い末端反復を持つ線状のゲノム (T5 系など) と見分けられない。
    /// 先頭 9 塩基の各位置で、癖の塩基の割合を 20〜39 塩基目の組成と比べた log2 の比の平均を癖の強さとし、C_癖の下限 以上なら Tn5 とみなす。
    /// (公開データで、Nextera の 8 件は 0.45〜0.64、それ以外の 5 件は 0.11 以下だった)
    /// </remarks>
    internal static class Tn5Sniffer
    {
        #region 定数

        /// <summary>
        /// Tn5 の挿入でリードの先頭に残る癖の配列
        /// </summary>
        public const string C_癖の配列 = "GTTTTAAAC";

        /// <summary>
        /// Tn5 とみなす癖の強さの下限
        /// </summary>
        public const double C_癖の下限 = 0.35D;

        /// <summary>
        /// 標本のリード数
        /// </summary>
        public const int C_標本数 = 20_000;

        /// <summary>
        /// 背景の組成を測る区間の始まり (0 始まり)
        /// </summary>
        private const int C_背景の始まり = 20;

        /// <summary>
        /// 背景の組成を測る区間の終わり (この位置を含まない)
        /// </summary>
        private const int C_背景の終わり = 40;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リードのファイル群が Tn5 で作ったライブラリか (標本の癖の強さの平均で決め、ログに書く)
        /// </summary>
        /// <param name="p_パス群">リードのファイル</param>
        /// <returns>Tn5 とみなせば真</returns>
        public static bool IsTn5(IEnumerable<string> p_パス群)
        {
            List<double> l_強さ群 = [];
            foreach (var l_パス in p_パス群.Where(static x => !string.IsNullOrWhiteSpace(x)))
            {
                List<string> l_標本 = [];
                using (var l_読み込み = new FastqReader(l_パス))
                {
                    while (l_標本.Count < C_標本数 && l_読み込み.Has続き())
                    {
                        l_標本.Add(l_読み込み.Get_次のリード_軽量().A_生リード!);
                    }
                }

                if (Get_癖の強さ(l_標本) is { } l_強さ)
                {
                    l_強さ群.Add(l_強さ);
                }
            }

            if (l_強さ群.Count == 0)
            {
                return false;
            }

            var l_平均 = l_強さ群.Average();
            var l_IsTn5 = l_平均 >= C_癖の下限;
            if (l_IsTn5)
            {
                Logger.V_出力(メッセージID.Tn5のライブラリ, l_平均);
            }

            return l_IsTn5;
        }

        /// <summary>
        /// リードの先頭 9 塩基に残る Tn5 の癖の強さ
        /// </summary>
        /// <param name="p_リード群">リード</param>
        /// <returns>各位置の、癖の塩基の割合と背景の割合の log2 の比の平均 (測れなければ null)</returns>
        public static double? Get_癖の強さ(IEnumerable<string> p_リード群)
        {
            var l_数 = new long[C_背景の終わり, 4];
            foreach (var l_リード in p_リード群)
            {
                for (var l_位置 = 0; l_位置 < Math.Min(C_背景の終わり, l_リード.Length); l_位置++)
                {
                    var l_番号 = Consts.塩基文字.IndexOf(char.ToUpperInvariant(l_リード[l_位置]), StringComparison.Ordinal);
                    if (l_番号 >= 0)
                    {
                        l_数[l_位置, l_番号]++;
                    }
                }
            }

            var l_背景 = new double[4];
            for (var l_位置 = C_背景の始まり; l_位置 < C_背景の終わり; l_位置++)
            {
                for (var l_番号 = 0; l_番号 < 4; l_番号++)
                {
                    l_背景[l_番号] += l_数[l_位置, l_番号];
                }
            }

            var l_背景の総数 = l_背景.Sum();
            if (l_背景の総数 <= 0D)
            {
                return null;
            }

            var l_和 = 0D;
            for (var l_位置 = 0; l_位置 < C_癖の配列.Length; l_位置++)
            {
                var l_番号 = Consts.塩基文字.IndexOf(C_癖の配列[l_位置], StringComparison.Ordinal);
                var l_この位置 = Enumerable.Range(0, 4).Sum(x => l_数[l_位置, x]);
                if (l_この位置 == 0 || l_数[l_位置, l_番号] == 0 || l_背景[l_番号] <= 0D)
                {
                    return null;
                }

                l_和 += Math.Log2((double)l_数[l_位置, l_番号] / l_この位置 / (l_背景[l_番号] / l_背景の総数));
            }

            return l_和 / C_癖の配列.Length;
        }

        #endregion
    }
}
