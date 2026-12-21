using Tsugiki.Commons;

namespace Tsugiki.IO
{
    /// <summary>
    /// リードの先頭の積み上がりから、タイル状のアンプリコンを丸ごと読んだデータかを見分ける
    /// </summary>
    /// <remarks>
    /// プライマーから増やしたアンプリコンをそのまま (断片化せずに) ライブラリにすると、どのリードもプライマーの位置から始まり、
    /// リードの先頭 C_鍵の長さ 塩基が数百通りに集まる。そこで、標本のリードの先頭を鍵にして数え、
    /// 2 回以上出た鍵の回数の中央値の C_山の倍率 倍 (かつ C_山の下限 回) 以上出る鍵を山とし、
    /// 山が C_山の数の下限 個以上あって、山から始まるリードが C_積み上がりの割合の下限 以上ならアンプリコンとみなす。
    /// ファージの cos や pac の末端も山になるが、数個で全体の数 % なので外れる。
    /// アンプリコンを断片化してから読んだデータ (COVIDSeq、Nextera) は山が 1 割余りしかなく、深いショットガン (インフルエンザ PR8 で 24%、SPO1 で 31%) と見分けられないので、-amp on で指定してもらう。
    /// (公開データで、丸ごと読んだアンプリコン 4 件は 82〜98%、断片化したもの 3 件は 3〜14%、ショットガンの 17 件は 0〜32% (SPO1 と PR8 の先頭 10 万組が 31%) だった)
    /// </remarks>
    internal static class AmpliconSniffer
    {
        #region 定数

        /// <summary>
        /// アンプリコンとみなす、山から始まるリードの割合の下限
        /// </summary>
        public const double C_積み上がりの割合の下限 = 0.7D;

        /// <summary>
        /// アンプリコンとみなす、山の数の下限
        /// </summary>
        public const int C_山の数の下限 = 20;

        /// <summary>
        /// 鍵にするリードの先頭の塩基数
        /// </summary>
        public const int C_鍵の長さ = 20;

        /// <summary>
        /// 山とみなす回数の、2 回以上出た鍵の回数の中央値に対する倍率
        /// </summary>
        public const int C_山の倍率 = 20;

        /// <summary>
        /// 山とみなす回数の下限
        /// </summary>
        public const int C_山の下限 = 20;

        /// <summary>
        /// ファイルごとの標本のリード数
        /// </summary>
        public const int C_標本数 = 200_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リードのファイル群が、アンプリコンを丸ごと読んだデータか (結果をログに書く)
        /// </summary>
        /// <param name="p_パス群">リードのファイル</param>
        /// <returns>アンプリコンとみなせば真</returns>
        public static bool Isアンプリコン(IEnumerable<string> p_パス群)
        {
            Dictionary<string, int> l_数 = new(StringComparer.Ordinal);
            foreach (var l_パス in p_パス群.Where(static x => !string.IsNullOrWhiteSpace(x)))
            {
                using var l_読み込み = new FastqReader(l_パス);
                for (var l_読んだ数 = 0; l_読んだ数 < C_標本数 && l_読み込み.Has続き(); l_読んだ数++)
                {
                    var l_リード = l_読み込み.Get_次のリード_軽量().A_生リード!;
                    if (l_リード.Length >= C_鍵の長さ)
                    {
                        var l_鍵 = l_リード[..C_鍵の長さ].ToUpperInvariant();
                        l_数[l_鍵] = l_数.GetValueOrDefault(l_鍵) + 1;
                    }
                }
            }

            var (l_山の数, l_割合) = Get_積み上がり(l_数.Values);
            var l_Isアンプリコン = l_山の数 >= C_山の数の下限 && l_割合 >= C_積み上がりの割合の下限;
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] リードの先頭の積み上がり: 山 {l_山の数} 個、山から始まるリード {l_割合:P1}{(l_Isアンプリコン ? "。タイル状のアンプリコンを丸ごと読んだデータとみなす" : string.Empty)}"));
            return l_Isアンプリコン;
        }

        /// <summary>
        /// 鍵ごとの回数から、山の数と山から始まるリードの割合を求める
        /// </summary>
        /// <param name="p_回数群">鍵ごとの回数</param>
        /// <returns>山の数と、山の回数の和の全体に対する割合 (リードがなければ 0)</returns>
        public static (int A_山の数, double A_割合) Get_積み上がり(IEnumerable<int> p_回数群)
        {
            var l_回数群 = p_回数群.ToList();
            var l_総数 = l_回数群.Sum(static x => (long)x);
            if (l_総数 == 0L)
            {
                return (0, 0D);
            }

            var l_2回以上 = l_回数群.Where(static x => x >= 2).Order().ToList();
            var l_中央値 = l_2回以上.Count == 0 ? 1 : l_2回以上[(l_2回以上.Count - 1) / 2];
            var l_下限 = Math.Max(C_山の下限, C_山の倍率 * l_中央値);
            var l_山 = l_回数群.Where(x => x >= l_下限).ToList();
            return (l_山.Count, (double)l_山.Sum(static x => (long)x) / l_総数);
        }

        #endregion
    }
}
