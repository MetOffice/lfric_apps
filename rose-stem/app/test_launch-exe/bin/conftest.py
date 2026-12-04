import pytest


@pytest.fixture(autouse=True, scope='function')
def default_launcher_environment(monkeypatch):
    """
    Sets the default environment used by the lfric launcher.

    Set when entering each function so no cross-contamination occurs.

    """
    monkeypatch.setenv("BIN_DIR", ".")
    monkeypatch.setenv("CORES_PER_NODE_OVERRIDE", "0")
    monkeypatch.setenv("EXTRA_LAUNCHER_OPTS", "")
    monkeypatch.setenv("INTERLEAVE_EXECS", "False")
    monkeypatch.setenv("MEMORY_PROFILE", "False")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    monkeypatch.setenv("PAT_EXE_EXTEN", "")
    monkeypatch.setenv("RANKS_DEPTH_PAD", "1")
    monkeypatch.setenv("TOTAL_RANKS", "1")
    monkeypatch.setenv("XIOS_SERVER_EXEC_PATH", "xios_server.exe")
    monkeypatch.setenv("XIOS_SERVER_MODE", "False")
    monkeypatch.setenv("XIOS_SERVER_RANKS", "0")
    monkeypatch.setenv("mpi_parts_xios", "0")
    monkeypatch.setenv("xios_nodes", "0")
