namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 配列の目印 (連続する w 個の k-mer の中で、ハッシュが最小の k-mer) を取る
    /// </summary>
    /// <remarks>
    /// 同じ配列からは同じ目印が選ばれるので、誤りの多い長いリードどうしでも、誤りのない所の目印が一致して位置の見当がつく
    /// (minimap と同じ考え方)。k-mer は順鎖と逆鎖の小さい方を代表にする。
    /// </remarks>
    internal static class Minimizer
    {
        #region 定数

        /// <summary>
        /// k-mer の長さ (奇数なので自分の逆相補と一致しない)
        /// </summary>
        public const int C_k長 = 15;

        /// <summary>
        /// 目印を 1 つ選ぶ窓の k-mer の数
        /// </summary>
        public const int C_窓 = 10;

        /// <summary>
        /// k-mer の値が取る範囲
        /// </summary>
        private const uint C_マスク = (1U << (2 * C_k長)) - 1U;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 目印を位置の順に返す
        /// </summary>
        /// <param name="p_配列">符号の列</param>
        /// <returns>目印 (上位 32 ビットがハッシュ、次の 31 ビットが位置、最下位ビットが逆鎖を代表にしたか)</returns>
        public static ulong[] Get_目印群(ReadOnlySpan<byte> p_配列)
        {
            var l_数 = p_配列.Length - C_k長 + 1;
            if (l_数 <= 0)
            {
                return [];
            }

            var l_値群 = new ulong[l_数];
            uint l_順 = 0U;
            uint l_逆 = 0U;
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                l_順 = ((l_順 << 2) | p_配列[l_位置]) & C_マスク;
                l_逆 = (l_逆 >> 2) | ((uint)(3 - p_配列[l_位置]) << (2 * (C_k長 - 1)));
                var l_始まり = l_位置 - C_k長 + 1;
                if (l_始まり >= 0)
                {
                    var l_Is逆 = l_逆 < l_順;
                    l_値群[l_始まり] = ((ulong)Get_ハッシュ(l_Is逆 ? l_逆 : l_順) << 32) | ((ulong)(uint)l_始まり << 1) | (l_Is逆 ? 1UL : 0UL);
                }
            }

            List<ulong> l_結果 = new(l_数 / 4);
            var l_最小の位置 = -1;
            var l_窓 = Math.Min(C_窓, l_数);
            for (var l_末尾 = l_窓 - 1; l_末尾 < l_数; l_末尾++)
            {
                var l_前の最小 = l_最小の位置;
                if (l_最小の位置 < l_末尾 - l_窓 + 1)
                {
                    l_最小の位置 = l_末尾 - l_窓 + 1;
                    for (var l_位置 = l_最小の位置 + 1; l_位置 <= l_末尾; l_位置++)
                    {
                        if ((l_値群[l_位置] >> 32) < (l_値群[l_最小の位置] >> 32))
                        {
                            l_最小の位置 = l_位置;
                        }
                    }
                }
                else if ((l_値群[l_末尾] >> 32) < (l_値群[l_最小の位置] >> 32))
                {
                    l_最小の位置 = l_末尾;
                }

                if (l_最小の位置 != l_前の最小)
                {
                    l_結果.Add(l_値群[l_最小の位置]);
                }
            }

            return [.. l_結果];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// k-mer の値を混ぜる (範囲の中で 1 対 1。minimap の hash64 と同じ)
        /// </summary>
        /// <param name="p_値">k-mer の値</param>
        /// <returns>混ぜた値</returns>
        private static uint Get_ハッシュ(uint p_値)
        {
            ulong l_値 = p_値;
            l_値 = (~l_値 + (l_値 << 21)) & C_マスク;
            l_値 ^= l_値 >> 24;
            l_値 = (l_値 + (l_値 << 3) + (l_値 << 8)) & C_マスク;
            l_値 ^= l_値 >> 14;
            l_値 = (l_値 + (l_値 << 2) + (l_値 << 4)) & C_マスク;
            l_値 ^= l_値 >> 28;
            l_値 = (l_値 + (l_値 << 31)) & C_マスク;
            return (uint)l_値;
        }

        #endregion
    }
}
