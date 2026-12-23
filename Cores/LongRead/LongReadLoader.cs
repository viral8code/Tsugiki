using Tsugiki.Commons;
using Tsugiki.IO;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 長いリードの FASTQ を読み、組み立てに使うリードを選ぶ
    /// </summary>
    /// <remarks>
    /// 単離ウイルスの Nanopore データは深さが数百から数万倍になるので、全部は持たない。
    /// 短いリードと平均品質の低いリードを除き、残りが予算を超えるときは、ファイルの並びから決まる擬似乱数の順で予算まで取る
    /// (長さや品質の高い順に取ると、長いキメラや連結体に偏り、分子の端の数え方も歪むため)。
    /// </remarks>
    internal static class LongReadLoader
    {
        #region 定数

        /// <summary>
        /// 使うリードの長さの下限
        /// </summary>
        public const int C_長さの下限 = 1000;

        /// <summary>
        /// 使うリードの平均品質 (誤り率の平均を Phred に直したもの) の下限
        /// </summary>
        public const double C_平均品質の下限 = 10D;

        /// <summary>
        /// 読み込む塩基数の予算
        /// </summary>
        public const long C_塩基数の予算 = 120_000_000L;

        /// <summary>
        /// FASTQ の品質の Phred オフセット
        /// </summary>
        private const int C_Phredオフセット = 33;

        /// <summary>
        /// ライゲーションの調製で分子の 5' 端に付くアダプターの末尾
        /// </summary>
        public const string C_アダプター = "CGTTCAGTTACGTATTGCT";

        /// <summary>
        /// アダプターを探す、リードの端からの長さ
        /// </summary>
        private const int C_アダプターを探す長さ = 150;

        /// <summary>
        /// アダプターとみなす編集距離の上限
        /// </summary>
        private const int C_アダプターの違いの上限 = 4;

        #endregion

        #region 内部変数

        /// <summary>
        /// 品質の文字ごとの誤り率 (超高深度では塩基が数十億になるので、塩基ごとにべき乗を計算しない)
        /// </summary>
        private static readonly double[] S_誤り率の表 = [.. Enumerable.Range(0, 256).Select(static x => Math.Pow(10D, -(x - C_Phredオフセット) / 10D))];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 使うリードを塩基 (0 から 3) の列にして返す
        /// </summary>
        /// <param name="p_パス">FASTQ (gzip 可) のパス</param>
        /// <param name="p_予算">読み込む塩基数の予算</param>
        /// <param name="p_長さの下限">使うリードの長さの下限</param>
        /// <returns>選んだリード (ファイルの並び順)</returns>
        public static List<byte[]> Get_リード群(string p_パス, long p_予算 = C_塩基数の予算, int p_長さの下限 = C_長さの下限)
        {
            List<(int A_番号, int A_長さ)> l_候補 = [];
            var l_総数 = 0;
            var l_総塩基数 = 0L;
            foreach (var (_, l_配列, l_品質) in Get_レコード群(p_パス))
            {
                if (l_配列.Length >= p_長さの下限 && Get_平均品質(l_品質) >= C_平均品質の下限)
                {
                    l_候補.Add((l_総数, l_配列.Length));
                    l_総塩基数 += l_配列.Length;
                }

                l_総数++;
            }

            var l_使う = new bool[l_総数];
            var l_使う塩基数 = 0L;
            foreach (var (l_番号, l_長さ) in l_候補.OrderBy(static x => Get_擬似乱数(x.A_番号)))
            {
                if (l_使う塩基数 >= p_予算)
                {
                    break;
                }

                l_使う[l_番号] = true;
                l_使う塩基数 += l_長さ;
            }

            List<byte[]> l_結果 = [];
            var l_位置 = 0;
            foreach (var (_, l_配列, _) in Get_レコード群(p_パス))
            {
                if (l_使う[l_位置++])
                {
                    l_結果.Add(LongSequence.Get_符号列(Get_アダプターを除いた配列(l_配列)));
                }
            }

            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 長いリード {l_総数:N0} 本のうち、長さ {p_長さの下限} bp 以上・平均品質 {C_平均品質の下限} 以上は {l_候補.Count:N0} 本 ({l_総塩基数 / 1e6:F0} Mb)、使うのは {l_結果.Count:N0} 本 ({l_使う塩基数 / 1e6:F0} Mb)"));
            if (p_長さの下限 == C_長さの下限 && l_候補.Count < l_総数 / 5)
            {
                var l_文 = FormattableString.Invariant($"[Warning] 長さか品質で除いたリードが多い。アンプリコン (ARTIC など) のリードなら {Consts.引数キー.プライマー} か {Consts.引数キー.アンプリコン} {Consts.アダプター切り名.常に} を指定する");
                Logger.V_出力_そのまま(l_文);
                Logger.V_出力_画面だけ(l_文);
            }

            return l_結果;
        }

        /// <summary>
        /// 両端に残ったアダプターを落とした配列
        /// </summary>
        /// <remarks>
        /// ベースコーラーの切り残しがあると、分子の端の先にアダプターの塩基が付いたまま組み上がる。
        /// 5' 端ではアダプターの終わりまでを、3' 端ではアダプターの逆相補の始まりからを落とす。
        /// </remarks>
        /// <param name="p_配列">リードの配列</param>
        /// <returns>落とした配列</returns>
        public static string Get_アダプターを除いた配列(string p_配列)
        {
            var l_から = Get_アダプターの終わり(p_配列.AsSpan(0, Math.Min(C_アダプターを探す長さ, p_配列.Length)), C_アダプター) ?? 0;
            var l_尾の長さ = Math.Min(C_アダプターを探す長さ, p_配列.Length - l_から);
            var l_尾 = LongSequence.Get_文字列(LongSequence.Get_逆相補(LongSequence.Get_符号列(p_配列[^l_尾の長さ..])));
            var l_まで = p_配列.Length - (Get_アダプターの終わり(l_尾, C_アダプター) ?? 0);
            return l_から == 0 && l_まで == p_配列.Length ? p_配列 : p_配列[l_から..l_まで];
        }

        /// <summary>
        /// アダプターが最もよく当たる所の終わり
        /// </summary>
        /// <param name="p_窓">探す範囲</param>
        /// <param name="p_アダプター">アダプター</param>
        /// <returns>終わりの位置、当たらなければ null</returns>
        private static int? Get_アダプターの終わり(ReadOnlySpan<char> p_窓, string p_アダプター)
        {
            // 窓のどこからでも始められる編集距離 (行がアダプター、列が窓)
            var l_列 = new int[p_アダプター.Length + 1];
            for (var l_i = 0; l_i <= p_アダプター.Length; l_i++)
            {
                l_列[l_i] = l_i;
            }

            var l_最良 = C_アダプターの違いの上限 + 1;
            var l_終わり = 0;
            for (var l_j = 0; l_j < p_窓.Length; l_j++)
            {
                var l_斜め = 0;
                for (var l_i = 1; l_i <= p_アダプター.Length; l_i++)
                {
                    var l_値 = Math.Min(l_斜め + (p_アダプター[l_i - 1] == p_窓[l_j] ? 0 : 1), Math.Min(l_列[l_i], l_列[l_i - 1]) + 1);
                    l_斜め = l_列[l_i];
                    l_列[l_i] = l_値;
                }

                if (l_列[^1] < l_最良)
                {
                    l_最良 = l_列[^1];
                    l_終わり = l_j + 1;
                }
            }

            return l_最良 <= C_アダプターの違いの上限 ? l_終わり : null;
        }

        /// <summary>
        /// 品質の列の平均 (塩基ごとの誤り率を平均してから Phred に直す)
        /// </summary>
        /// <param name="p_品質">FASTQ の品質の行</param>
        /// <returns>平均品質</returns>
        public static double Get_平均品質(string p_品質)
        {
            var l_合計 = 0D;
            foreach (var l_文字 in p_品質)
            {
                l_合計 += S_誤り率の表[(byte)l_文字];
            }

            return p_品質.Length == 0 ? 0D : -10D * Math.Log10(l_合計 / p_品質.Length);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// FASTQ の全レコードを順に返す
        /// </summary>
        /// <param name="p_パス">FASTQ のパス</param>
        /// <returns>(ID, 配列, 品質)</returns>
        private static IEnumerable<(string A_ID, string A_配列, string A_品質)> Get_レコード群(string p_パス)
        {
            using var l_読み込み = new FastqReader(p_パス);
            while (l_読み込み.Has続き())
            {
                yield return l_読み込み.Get_次のレコード();
            }
        }

        /// <summary>
        /// 番号から決まる擬似乱数 (SplitMix64 の仕上げ)
        /// </summary>
        /// <param name="p_番号">リードの番号</param>
        /// <returns>擬似乱数</returns>
        private static ulong Get_擬似乱数(int p_番号)
        {
            var l_値 = unchecked(((ulong)p_番号 + 1UL) * 0x9E3779B97F4A7C15UL);
            l_値 = unchecked((l_値 ^ (l_値 >> 30)) * 0xBF58476D1CE4E5B9UL);
            l_値 = unchecked((l_値 ^ (l_値 >> 27)) * 0x94D049BB133111EBUL);
            return l_値 ^ (l_値 >> 31);
        }

        #endregion
    }
}
