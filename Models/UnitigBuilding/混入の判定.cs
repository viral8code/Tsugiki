namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 1 本の配列の、混入の判定
    /// </summary>
    /// <param name="A_成分番号">k-1 塩基の重なりで繋がる成分の番号 (本体は 1)</param>
    /// <param name="A_相対深さ">間引く前の深さの、本体に対する比 (測れなければ null)</param>
    /// <param name="A_Is混入の疑い">宿主やベクター由来の疑いがあるか</param>
    /// <param name="A_Is本体グループ">本体と深さの近い成分の集まり (本体グループ) に入るか (分節ゲノムの分節など)</param>
    internal sealed record 混入の判定(int A_成分番号, double? A_相対深さ, bool A_Is混入の疑い, bool A_Is本体グループ = false);
}
