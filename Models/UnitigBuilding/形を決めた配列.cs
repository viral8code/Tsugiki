namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 形を決めた配列
    /// </summary>
    /// <param name="A_配列">書き出す塩基列 (環状なら 1 周ぶん、重なりなし)</param>
    /// <param name="A_形">配列の形</param>
    /// <param name="A_末端反復長">末端反復の長さ (末端反復でなければ 0)</param>
    /// <param name="A_Is継ぎ目に枝">環の継ぎ目に短い行き止まりの枝があったか (積み上がりがなくても環状とは決めない)</param>
    internal sealed record 形を決めた配列(string A_配列, 配列の形 A_形, int A_末端反復長 = 0, bool A_Is継ぎ目に枝 = false);
}
