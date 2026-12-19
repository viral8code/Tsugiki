namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 形を決めた配列
    /// </summary>
    /// <param name="A_配列">書き出す塩基列 (環状なら 1 周ぶん、重なりなし)</param>
    /// <param name="A_形">配列の形</param>
    /// <param name="A_末端反復長">末端反復の長さ (末端反復でなければ 0)</param>
    /// <param name="A_Is継ぎ目に枝">環の継ぎ目に短い行き止まりの枝があったか (積み上がりがなくても環状とは決めない)</param>
    /// <param name="A_Is深さで決めた">末端反復を端の積み上がりではなく深さの段差で決めたか (端は内側へずれうる)</param>
    /// <param name="A_Is端の消えるライブラリ">分子の端が残らない作り方 (Tn5) のライブラリで、積み上がりのなさを環状の根拠にできず保留したか</param>
    internal sealed record 形を決めた配列(string A_配列, 配列の形 A_形, int A_末端反復長 = 0, bool A_Is継ぎ目に枝 = false, bool A_Is深さで決めた = false, bool A_Is端の消えるライブラリ = false)
    {
        #region 公開プロパティ

        /// <summary>
        /// 混入の判定 (まだ決めていなければ null)
        /// </summary>
        public 混入の判定? A_混入 { get; init; }

        /// <summary>
        /// 配列の中で、読み誤りとみて潰した泡の数
        /// </summary>
        public int A_潰した泡数 { get; init; }

        #endregion
    }
}
