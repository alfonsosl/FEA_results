import pytest

from fea_results.samples import write_all


@pytest.fixture(scope="session")
def samples(tmp_path_factory):
    """Juego completo de ficheros de ejemplo (se genera una vez por sesión)."""
    return write_all(tmp_path_factory.mktemp("samples"))
