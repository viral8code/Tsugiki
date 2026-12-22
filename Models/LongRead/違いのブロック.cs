namespace Tsugiki.Models.LongRead
{
    /// <summary>
    /// 違いの揃い方でリードを 2 つの側に分けられる、配列の上のまとまり
    /// </summary>
    /// <param name="A_配列番号">配列の番号 (0 から)</param>
    /// <param name="A_位置群">違いの位置 (昇順)</param>
    /// <param name="A_票">側の寄ったリードの番号と、読んだ違いの数の差 (正は配列の塩基に合う側、負はもう一方の側)</param>
    /// <param name="A_親側の数">配列の塩基に合う側のリードの数</param>
    /// <param name="A_他側の数">もう一方の側のリードの数</param>
    internal sealed record 違いのブロック(int A_配列番号, int[] A_位置群, IReadOnlyList<(int A_リード, int A_差)> A_票, int A_親側の数, int A_他側の数);
}
