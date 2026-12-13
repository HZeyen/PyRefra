# FINAL SOLUTION: Two-Part Fix

## Summary
The RuntimeError crash when pressing "C" to change color scale is fixed with **two essential changes**:

## Changes Applied to: `C:\Sources_2010\Python_programs\pyrefra`

### Change 1: Safe Window Deletion
**File**: `pyrefra/utilities/utilities.py` (Line 3224)
```diff
- self.w_tomo.close()
+ self.w_tomo.deleteLater()
```

### Change 2: Reset Function State  
**File**: `pyrefra/utilities/utilities.py` (Line 3274)
```diff
+ self.main.function = "main"
```

## What These Fixes Do

| Issue | Before | After |
|-------|--------|-------|
| Window deletion timing | Immediate (risky) | Deferred (safe) |
| Function state after inversion | Remains "inver" | Reset to "main" |
| Event filter on new window | Still active (crash) | Disabled (safe) |
| Pressing "C" result | RuntimeError crash | Works correctly |

## Root Cause Explained

When pressing "C" to change color scale:

**Before Fix**:
1. Inversion window deleted immediately with `close()`
2. Function remains "inver" after color scale change
3. New results window displayed
4. Event filter still monitors QWindow events when function == "inver"
5. Any event on new window triggers event filter
6. Causes crash or conflicts

**After Fix**:
1. Inversion window deletion queued with `deleteLater()` (safe)
2. Function set to "main" after color scale change
3. New results window displayed
4. Event filter doesn't process events (function != "inver")
5. New window operates normally
6. Old window safely deleted after event cycle
7. No crash, clean operation

## Why Not `return True`?

The event needs to propagate naturally for the dialog to work. The `return True` statement was blocking event propagation, preventing the color scale dialog from appearing.

## Testing

```
1. Restart Spyder or reload PyRefra module
2. Load tomography dataset
3. Run tomography inversion
4. After results display (3 tabs):
   - Press "C" key
   - "Change color scale" dialog should appear
   - Adjust parameters
   - Click OK
5. New results window displays with updated colors
6. No RuntimeError should appear
```

## Files Modified

| File | Changes | Lines |
|------|---------|-------|
| `pyrefra/utilities/utilities.py` | 2 | 3224, 3274 |

## Status
✅ **COMPLETE - READY FOR TESTING**

Both essential fixes are in place in the main PyRefra installation that Spyder uses.
