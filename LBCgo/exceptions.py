"""Warning classes of LBCgo.

`LBCgoWarning` is a plain ``UserWarning`` subclass, deliberately *not* an
``AstropyUserWarning``: ``lbcproc`` silences ``AstropyWarning`` and
``AstropyUserWarning`` at import (astropy's WCS/FITS chatter), and LBCgo's
own warnings (stale per-chip flats, implausible epochs, skipped QA) must
still reach the user.
"""

__all__ = ['LBCgoWarning']


class LBCgoWarning(UserWarning):
    """A problem LBCgo noticed and worked around, which the user should see."""
