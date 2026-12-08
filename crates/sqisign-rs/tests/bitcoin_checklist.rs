//! The Bitcoin key-management checklist (the example `bitcoin_checklist`,
//! whose rows this test shares) as assertions: rows 0 to 6 pass on one
//! SQIsign/MIKE key at the shared level-I prime, row 7 (multisig) is
//! pending with its reason.

#[path = "../examples/bitcoin_checklist/rows.rs"]
mod rows;

#[test]
fn checklist_rows_0_to_6_pass_and_7_is_pending() {
    let rows = rows::run_all();
    assert_eq!(rows.len(), 8);
    for (i, row) in rows.iter().enumerate().take(7) {
        assert!(row.is_done(), "row {i}");
    }
    assert!(matches!(rows[7], rows::Row::Skipped(_)));
    let table = rows::table(&rows);
    assert_eq!(table.matches("| done |").count(), 7);
    assert_eq!(table.matches("| pending |").count(), 1);
}
