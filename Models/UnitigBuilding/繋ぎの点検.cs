namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 繋いだ所を、リード対の数と距離で点検した結果
    /// </summary>
    /// <param name="A_配列番号">配列の番号 (0 から)</param>
    /// <param name="A_位置">繋いだ所の真ん中 (配列の頭を 1 とする)</param>
    /// <param name="A_判定">判定</param>
    /// <param name="A_見込み">またぐ対の数の見込み</param>
    /// <param name="A_実際">またぐ対の数</param>
    /// <param name="A_ずれ">またぐ対の数と距離から見積もった、組んだ長さから本当の長さを引いた値 (塩基。またぐ対がなければ 0)</param>
    internal sealed record 繋ぎの点検(int A_配列番号, int A_位置, 点検の判定 A_判定, double A_見込み, int A_実際, int A_ずれ)
    {
        #region 公開プロパティ

        /// <summary>
        /// 誤って繋いだ疑いがあるか
        /// </summary>
        public bool A_Is疑わしい => this.A_判定 is 点検の判定.対がない or 点検の判定.距離が合わない;

        #endregion
    }
}
