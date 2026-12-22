namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 長いリードの経路で使う、塩基を 0 から 3 で持つ列の変換
    /// </summary>
    internal static class LongSequence
    {
        #region 定数

        /// <summary>
        /// 符号の順の塩基の文字
        /// </summary>
        private const string C_塩基の文字 = "ACGT";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 文字の配列を符号の列にする (ACGT 以外は A にする)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>符号の列</returns>
        public static byte[] Get_符号列(string p_配列)
        {
            var l_結果 = new byte[p_配列.Length];
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                l_結果[l_位置] = p_配列[l_位置] switch
                {
                    'C' or 'c' => 1,
                    'G' or 'g' => 2,
                    'T' or 't' => 3,
                    _ => 0,
                };
            }

            return l_結果;
        }

        /// <summary>
        /// 符号の列を文字の配列にする
        /// </summary>
        /// <param name="p_符号列">符号の列</param>
        /// <returns>配列</returns>
        public static string Get_文字列(ReadOnlySpan<byte> p_符号列)
        {
            var l_結果 = new char[p_符号列.Length];
            for (var l_位置 = 0; l_位置 < p_符号列.Length; l_位置++)
            {
                l_結果[l_位置] = C_塩基の文字[p_符号列[l_位置]];
            }

            return new string(l_結果);
        }

        /// <summary>
        /// 逆相補の符号の列
        /// </summary>
        /// <param name="p_符号列">符号の列</param>
        /// <returns>逆相補</returns>
        public static byte[] Get_逆相補(ReadOnlySpan<byte> p_符号列)
        {
            var l_結果 = new byte[p_符号列.Length];
            for (var l_位置 = 0; l_位置 < p_符号列.Length; l_位置++)
            {
                l_結果[p_符号列.Length - 1 - l_位置] = (byte)(3 - p_符号列[l_位置]);
            }

            return l_結果;
        }

        #endregion
    }
}
