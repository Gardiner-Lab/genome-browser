"""
Who is making the request.

The Genome Browser keeps no accounts of its own. Behind the proxy it trusts
the ``X-Suite-User`` header, which nginx sets after the portal's ``/api/check``
confirms the session; the header names the signed-in member.

The suite administrator is deliberately not looked up here: that account
manages accounts and labs in the portal and has no extra rights in this
module. What a member may do comes from their labs and their role in each
(``labs_reader``, ``access``).
"""

from typing import Optional

from flask import request


# The header the proxy sets to the signed-in member (see the design's
# "Identity is proxy-trusted" convention). It is the only source of identity.
SUITE_USER_HEADER = 'X-Suite-User'


class Unauthenticated(Exception):
    """
    No signed-in member on the request.

    Raised by :func:`require_member` so an endpoint can let it turn into a 401;
    behind the proxy this should not happen for a protected route, because
    nginx only passes a request on once ``/api/check`` has set the header.
    """


def current_member() -> Optional[str]:
    """
    The signed-in member from ``X-Suite-User``, or ``None`` when it is absent.

    Reads the header the proxy sets; surrounding whitespace is stripped and an
    empty header reads as absent. Callers that require a member use
    :func:`require_member`, which turns the absent case into 401 behaviour.
    """
    member = (request.headers.get(SUITE_USER_HEADER) or '').strip()
    return member or None


def require_member() -> str:
    """
    The signed-in member, or :class:`Unauthenticated` when the header is absent.

    The 401 behaviour the design calls for: an endpoint that needs a member
    lets this raise, and the app turns it into an HTTP 401. The proxy normally
    guarantees the header, so this guards the unproxied/misconfigured case.
    """
    member = current_member()
    if member is None:
        raise Unauthenticated('No signed-in member on the request')
    return member
