namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 出力に乗らなかったリードだけを組んだ結果
    /// </summary>
    /// <param name="A_足す配列群">出力に足す配列 (長い順)</param>
    /// <param name="A_残った数">出力に乗らなかったリードの対の数</param>
    /// <param name="A_見送った長さ">組めた配列が多すぎて足すのをやめたとき、その長さの合計 (足したなら 0)</param>
    internal sealed record 残りの組み立て(List<string> A_足す配列群, long A_残った数, long A_見送った長さ);
}
