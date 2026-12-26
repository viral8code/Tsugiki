namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 辿る向きつきの k-mer (63 塩基まで。A・C・G・T を 0〜3 で詰めた値)
    /// </summary>
    /// <param name="A_順">辿る向きの値</param>
    /// <param name="A_逆">逆相補の値</param>
    internal readonly record struct 両向きのkmer(UInt128 A_順, UInt128 A_逆)
    {
        /// <summary>
        /// 向きによらない値
        /// </summary>
        public UInt128 A_正規 => this.A_順 < this.A_逆 ? this.A_順 : this.A_逆;

        /// <summary>
        /// 末尾の塩基 (0〜3)
        /// </summary>
        public int A_末尾 => (int)(this.A_順 & 3);

        /// <summary>
        /// 後ろに 1 塩基進めた k-mer
        /// </summary>
        /// <param name="p_塩基">足す塩基 (0〜3)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>k-mer</returns>
        public 両向きのkmer Get_次(int p_塩基, int p_k長)
        {
            return new 両向きのkmer(((this.A_順 << 2) | (UInt128)p_塩基) & ((UInt128.One << (2 * p_k長)) - 1), (this.A_逆 >> 2) | ((UInt128)(3 - p_塩基) << (2 * (p_k長 - 1))));
        }

        /// <summary>
        /// 前に 1 塩基戻した k-mer
        /// </summary>
        /// <param name="p_塩基">足す塩基 (0〜3)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>k-mer</returns>
        public 両向きのkmer Get_前(int p_塩基, int p_k長)
        {
            var l_次 = new 両向きのkmer(this.A_逆, this.A_順).Get_次(3 - p_塩基, p_k長);
            return new 両向きのkmer(l_次.A_逆, l_次.A_順);
        }
    }
}
