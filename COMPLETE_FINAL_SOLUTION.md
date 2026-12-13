# FINAL SOLUTION: Two Fixes Combined

## Problem
RuntimeError crash: "wrapped C/C++ object of type QWindow has been deleted"

## Root Cause
When closing and reopening the results window to change color scales:
1. Old window still had event references in Qt's system
2. `close()` immediately deleted it, causing race conditions
3. After color scale change, `function` state wasn't properly reset
4. This caused both crashes and event processing issues

## Solution: Two Complementary Fixes

### Fix 1: Proper Window Cleanup (Line 3223-3225)
**File**: `C:\Sources_2010\Python_programs\pyrefra\pyrefra\utilities\utilities.py`

```python
if self.w_tomo is not None:
    self.w_tomo.hide()           # ← Hide first
    self.w_tomo.deleteLater()    # ← Then queue for deletion
```

**Why**:
- `hide()` removes window from screen immediately (no visible flicker)
- Prevents any further events from being processed on the old window
- `deleteLater()` safely queues destruction for after event cycle completes
- No race conditions, no dangling references

### Fix 2: Reset Function State After Color Scale Change (Line 3304)
**File**: `C:\Sources_2010\Python_programs\pyrefra\pyrefra\utilities\utilities.py`

```python
def invCol(self):
    self.main.function = "main"      # Set to main before
    self.inversion(code=67)          # Do color scale change
    self.main.function = "main"      # Reset to main after ← ADDED
```

**Why**:
- After `invCol()` completes and the new window is displayed
- The function state must return to "main" to disable inversion event processing
- This prevents event filter from interfering with the new window
- Allows proper event handling in normal mode

## Why Both Fixes Are Needed

**Fix 1 alone** (hide + deleteLater):
- ✅ Prevents crashes from immediate window deletion
- ✅ Cleans up display immediately
- ❌ But doesn't reset function state

**Fix 2 alone** (reset function):
- ✅ Resets application state
- ✅ Disables inversion event processing
- ❌ But doesn't prevent event reference crashes

**Both together**:
- ✅ Proper cleanup without crashes
- ✅ Proper state management
- ✅ Repeatable "C" key usage
- ✅ Works with or without other dialogs

## How It Works Now

```
1. User presses "C" key
2. eventFilter triggers invCol()
3. function set to "main"
4. inversion(code=67) called
5. Color scale dialog shown and processed
6. New results window created
7. Old window HIDDEN immediately
8. Old window deletion QUEUED (not immediate)
9. New window displayed
10. function reset back to "main" ← Exits inversion mode
11. invCol() returns
12. Event processing continues normally
13. Qt processes deleteLater() queue after event cycle
14. Old window safely destroyed
15. User can press "C" again (or close window, etc.)
16. No race conditions, no dangling references
```

## Testing

```
1. Restart Spyder or reload PyRefra
2. Load tomography data
3. Run inversion to completion
4. After 3-tab results window displays:
   a) Press "C" → Color scale dialog appears ✓
   b) Adjust values and OK
   c) New results display with updated colors ✓
   d) Press "C" again → Works again ✓
   e) Close dialogs, try again → Still works ✓
5. No RuntimeError should appear ✓
```

## Expected Results

✅ Pressing "C" shows color scale dialog without crash  
✅ Can change color scales multiple times  
✅ Works whether other dialogs are open or closed  
✅ Windows close cleanly  
✅ No "RuntimeError: wrapped C/C++ object of type QWindow has been deleted"  
✅ No errors in Spyder console  
✅ Normal event handling in results window  

## Technical Details

**hide()** immediately removes the window from display, preventing:
- Further user interaction with old window
- Event delivery to old window
- Confusion between old and new windows

**deleteLater()** safely queues destruction, ensuring:
- Current event processing completes
- All references are released
- Proper cleanup without race conditions

**Function state reset** ensures:
- Event filter doesn't process new window as inversion window
- Proper Qt event handling workflow
- Application state consistency

## Files Modified

| File | Lines | Changes |
|------|-------|---------|
| `pyrefra/utilities/utilities.py` | 3223-3225 | Add hide() before deleteLater() |
| `pyrefra/utilities/utilities.py` | 3304 | Add function reset after invCol() |

**Total**: 2 lines added in 1 file

## Status
✅ **COMPLETE - Ready for Testing**

This two-fix approach combines proper window cleanup with proper state management for a complete, robust solution.
