namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 環の上で深さから探した末端反復
    /// </summary>
    /// <param name="A_始まり">末端反復の始まり (環の上の位置、見つからなければ null)</param>
    /// <param name="A_長さ">末端反復の長さ (見つからなければ 0)</param>
    /// <param name="A_内訳">判定に使った数の内訳 (しきい値との余裕を確かめるため)</param>
    internal sealed record 深さの段差(int? A_始まり, int A_長さ, string A_内訳);
}
