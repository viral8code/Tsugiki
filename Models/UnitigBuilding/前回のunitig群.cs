namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 前に作った unitig 群と、その後に足した・除いた k-mer (変わった所だけを作り直すため)
    /// </summary>
    /// <param name="A_並び">前に作った unitig 群 (文字の順)</param>
    /// <param name="A_環群">そのうち、分岐のない閉路から作ったもの</param>
    /// <param name="A_変わったkmer">その後に足した・除いた k-mer の正規形</param>
    internal sealed record 前回のunitig群(IReadOnlyList<string> A_並び, IReadOnlySet<string> A_環群, HashSet<UInt128> A_変わったkmer);
}
