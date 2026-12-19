namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 読み誤りとみて潰した泡の記録
    /// </summary>
    /// <param name="A_残した道">残した (深い) 道</param>
    /// <param name="A_浅い道">消した (浅い) 道</param>
    /// <param name="A_種類">違いの種類</param>
    /// <param name="A_残した深さ">残した道の深さ (k-mer の出現回数の中央値)</param>
    /// <param name="A_消した深さ">消した道の深さ</param>
    internal sealed record 潰した泡(string A_残した道, string A_浅い道, 泡の種類 A_種類, double A_残した深さ, double A_消した深さ);
}
