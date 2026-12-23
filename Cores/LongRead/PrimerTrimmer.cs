using Tsugiki.IO;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// リードの両端のプライマーを探して、切る位置を決める
    /// </summary>
    /// <remarks>
    /// アンプリコンを丸ごと読んだリードは、(バーコードなど) + プライマー + 挿入 + 相手のプライマーの逆相補、の並びになる。
    /// 5' 端ではプライマーそのものを、3' 端では逆相補にしたリードの先頭で同じように探す。
    /// </remarks>
    internal sealed class PrimerTrimmer
    {
        #region 定数

        /// <summary>
        /// プライマーを探す、リードの端からの長さ
        /// </summary>
        private const int C_探す長さ = 150;

        /// <summary>
        /// 一致とみなす違いの、プライマーの長さに対する割合の上限
        /// </summary>
        private const double C_違いの割合の上限 = 0.2D;

        /// <summary>
        /// 一度に比べられるプライマーの長さ (長ければ挿入の側の塩基を使う)
        /// </summary>
        private const int C_長さの上限 = 64;

        #endregion

        #region 内部変数

        /// <summary>
        /// プライマーごとの、塩基ごとの一致する位置の印と、長さと、向き
        /// </summary>
        private readonly (ulong[] A_印, int A_長さ, int A_向き)[] _型群;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 探す準備をする
        /// </summary>
        /// <param name="p_プライマー群">プライマー</param>
        public PrimerTrimmer(IReadOnlyList<プライマー> p_プライマー群)
        {
            this._型群 = [.. p_プライマー群.Select(static x =>
            {
                var l_配列 = x.A_配列.Length > C_長さの上限 ? x.A_配列[^C_長さの上限..] : x.A_配列;
                var l_印 = new ulong[4];
                for (var l_番 = 0; l_番 < l_配列.Length; l_番++)
                {
                    foreach (var l_塩基 in Get_塩基群(l_配列[l_番]))
                    {
                        l_印[l_塩基] |= 1UL << l_番;
                    }
                }

                return (l_印, l_配列.Length, x.A_向き);
            })];
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// リードの 5' 端にある、いちばんよく合うプライマーを探す
        /// </summary>
        /// <param name="p_リード">符号の列</param>
        /// <returns>プライマーの始まりと終わり (含まない) と向き、なければ null</returns>
        public (int A_始まり, int A_終わり, int A_向き)? Get_プライマー(ReadOnlySpan<byte> p_リード)
        {
            var l_窓 = p_リード[..Math.Min(p_リード.Length, C_探す長さ)];
            (int A_始まり, int A_終わり, int A_向き)? l_結果 = null;
            var l_最良 = 0;
            foreach (var (l_印, l_長さ, l_向き) in this._型群)
            {
                var (l_違い, l_終わり) = Get_最小の違い(l_印, l_長さ, l_窓);
                if (l_違い > (int)(C_違いの割合の上限 * l_長さ))
                {
                    continue;
                }

                var l_得点 = l_長さ - (2 * l_違い);
                if (l_得点 > l_最良)
                {
                    l_最良 = l_得点;
                    l_結果 = (Math.Max(0, l_終わり - l_長さ), l_終わり, l_向き);
                }
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 型の全体を、列のどこかに当てたときの違いの最小 (Myers のビット並列の編集距離)
        /// </summary>
        /// <param name="p_印">塩基ごとの一致する位置</param>
        /// <param name="p_長さ">型の長さ (64 以下)</param>
        /// <param name="p_列">符号の列</param>
        /// <returns>違いの数と、当たりの終わり (含まない)</returns>
        private static (int A_違い, int A_終わり) Get_最小の違い(ulong[] p_印, int p_長さ, ReadOnlySpan<byte> p_列)
        {
            var l_正 = ulong.MaxValue;
            var l_負 = 0UL;
            var l_得点 = p_長さ;
            var l_最小 = p_長さ;
            var l_終わり = 0;
            var l_最上位 = 1UL << (p_長さ - 1);
            for (var l_位置 = 0; l_位置 < p_列.Length; l_位置++)
            {
                var l_一致 = p_印[p_列[l_位置]];
                var l_縦 = l_一致 | l_負;
                var l_横 = unchecked((((l_一致 & l_正) + l_正) ^ l_正) | l_一致);
                var l_横の正 = l_負 | ~(l_横 | l_正);
                var l_横の負 = l_正 & l_横;
                l_得点 += (l_横の正 & l_最上位) != 0UL ? 1 : (l_横の負 & l_最上位) != 0UL ? -1 : 0;
                l_横の正 <<= 1;
                l_横の負 <<= 1;
                l_正 = l_横の負 | ~(l_縦 | l_横の正);
                l_負 = l_横の正 & l_縦;
                if (l_得点 < l_最小)
                {
                    l_最小 = l_得点;
                    l_終わり = l_位置 + 1;
                }
            }

            return (l_最小, l_終わり);
        }

        /// <summary>
        /// あいまいな塩基が表す塩基 (0 から 3)
        /// </summary>
        /// <param name="p_文字">塩基の文字</param>
        /// <returns>塩基</returns>
        private static int[] Get_塩基群(char p_文字)
        {
            return p_文字 switch
            {
                'A' => [0],
                'C' => [1],
                'G' => [2],
                'T' => [3],
                'R' => [0, 2],
                'Y' => [1, 3],
                'S' => [1, 2],
                'W' => [0, 3],
                'K' => [2, 3],
                'M' => [0, 1],
                'B' => [1, 2, 3],
                'D' => [0, 2, 3],
                'H' => [0, 1, 3],
                'V' => [0, 1, 2],
                _ => [0, 1, 2, 3],
            };
        }

        #endregion
    }
}
