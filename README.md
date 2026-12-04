# RTR-1 — retention, not search, gates multi-generation RSI

**Status:** `AGI: NOT ESTABLISHED · RSI: EXPERIMENTAL · LEVEL E: NOT ESTABLISHED`

Sealed evidence bundle: `rtr1-retention-rsi-2026-12-04`.

- OMEGA seal: **OMEGA-000001918** (ALLOWED)
- Merkle root: `None`

## Verify

```bash
cd bundle
python3 -I verify_rtr1_offline.py .
```

The verifier imports no CAIN code. A seal certifies re-verification at sealing time; it is not an
external review. See `bundle/LIMITATIONS.md` and `bundle/MANIFEST.json`.
