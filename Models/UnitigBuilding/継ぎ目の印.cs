namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 長い配列の離れた 2 か所を直に続けた短い配列 (サブゲノム RNA の継ぎ目や PCR のキメラ) の、元の場所
    /// </summary>
    /// <param name="A_番号">長い配列の番号 (1 から)</param>
    /// <param name="A_手前の位置">継ぎ目の手前の塩基の、長い配列での位置 (1 から)</param>
    /// <param name="A_先の位置">継ぎ目の先の塩基の、長い配列での位置 (1 から)</param>
    /// <param name="A_Is逆">継ぎ目の前後で、長い配列での向きが逆になるか</param>
    internal sealed record 継ぎ目の印(int A_番号, int A_手前の位置, int A_先の位置, bool A_Is逆);
}
