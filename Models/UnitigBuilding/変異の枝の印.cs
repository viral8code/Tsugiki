namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 切ったまま残した、本物の違いとみた泡の枝の印
    /// </summary>
    /// <param name="A_泡番号">泡の番号 (1 から、同じ泡の 2 本の枝で同じ)</param>
    /// <param name="A_割合">この枝の割合</param>
    internal sealed record 変異の枝の印(int A_泡番号, double A_割合);
}
