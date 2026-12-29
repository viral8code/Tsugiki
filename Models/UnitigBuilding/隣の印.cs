namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 配列の端の先に、間の塩基は決まらないが、リード対で続くと分かっている別の配列
    /// </summary>
    /// <param name="A_番号">相手の番号 (1 から)</param>
    /// <param name="A_Is逆">この配列を順に読んだとき、相手が逆相補の向きか</param>
    /// <param name="A_組数">2 つの端を結ぶリード対の数</param>
    internal sealed record 隣の印(int A_番号, bool A_Is逆, int A_組数);
}
