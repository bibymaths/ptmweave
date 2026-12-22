"""Invalid options must fail before any source is read or downloaded."""
import pytest

from ptmweave import connectors


@pytest.mark.parametrize("name", list(connectors.sources()))
@pytest.mark.parametrize("operation", ["fetch", "read"])
def test_unknown_connector_options(name, operation):
    fn = getattr(connectors.module(name), operation)
    args = [None] if operation == "fetch" else [None, None]
    with pytest.raises(ValueError, match="unknown option.*exclude_no_redistributon"):
        fn(*args, exclude_no_redistributon=True)
