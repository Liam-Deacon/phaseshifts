"""The transport of version 0.1.8 for updates through a proxy. It needed Python 2 and is not offered any more."""

from phaseshifts._compat import not_offered

_REASON = "It worked only with Python 2. Use xmlrpc.client and urllib.request of Python, they know the proxy settings."

ProxyTransport = not_offered("phaseshifts.contrib.xmlrpc_urllib2_transport.ProxyTransport", _REASON)
checkProxySetting = not_offered("phaseshifts.contrib.xmlrpc_urllib2_transport.checkProxySetting", _REASON)
test = not_offered("phaseshifts.contrib.xmlrpc_urllib2_transport.test", _REASON)
