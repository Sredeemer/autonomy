import os
from typing import Optional
from dotenv import load_dotenv
from langchain_core.tools import tool

load_dotenv()


class DaytonaManager:
    _instance: Optional["DaytonaManager"] = None

    def __init__(self):
        self._client = None
        self._active_sandbox = None

    @classmethod
    def get_instance(cls) -> "DaytonaManager":
        if cls._instance is None:
            cls._instance = DaytonaManager()
        return cls._instance

    def get_client(self):
        if self._client is not None:
            return self._client

        from daytona import Daytona, DaytonaConfig

        api_key = os.getenv("DAYTONA_API_KEY")
        if not api_key:
            raise ValueError(
                "DAYTONA_API_KEY is not set in environment or .env file."
            )

        api_url = (
            os.getenv("DAYTONA_API_URL")
            or os.getenv("DAYTONA_SERVER_URL")
            or "https://app.daytona.io/api"
        )

        config = DaytonaConfig(api_key=api_key, api_url=api_url)
        self._client = Daytona(config=config)
        return self._client

    def get_or_create_sandbox(
        self,
        image: Optional[str] = None,
        name: Optional[str] = None,
        auto_stop_interval: int = 60,
    ):
        """Returns the currently active sandbox or creates a new one."""
        client = self.get_client()

        if self._active_sandbox is not None:
            try:
                # Refresh activity or verify sandbox is alive
                self._active_sandbox.refresh_activity()
                return self._active_sandbox
            except Exception:
                self._active_sandbox = None

        from daytona import CreateSandboxFromImageParams

        params = CreateSandboxFromImageParams(
            name=name or "docking-experiment-sandbox",
            image=image or "ubuntu:22.04",
            auto_stop_interval=auto_stop_interval,
        )
        self._active_sandbox = client.create(params=params, timeout=120)
        return self._active_sandbox

    def execute_command(
        self,
        command: str,
        cwd: Optional[str] = None,
        timeout: Optional[int] = 300,
    ) -> str:
        sandbox = self.get_or_create_sandbox()
        resp = sandbox.process.exec(command=command, cwd=cwd, timeout=timeout)
        exit_code = resp.exit_code
        output = resp.result or ""

        if exit_code == 0:
            return f"[Command Exited 0]\n{output}"
        else:
            return f"[Command Failed with Exit Code {exit_code}]\n{output}"

    def run_python_code(self, code: str) -> str:
        sandbox = self.get_or_create_sandbox()
        # Execute python via bash command or python3 -c
        escaped_script = code.replace("'", "'\\''")
        command = f"python3 -c '{escaped_script}'"
        return self.execute_command(command=command)

    def write_file(self, path: str, content: str) -> str:
        sandbox = self.get_or_create_sandbox()
        content_bytes = content.encode("utf-8")
        sandbox.fs.upload_file(src=content_bytes, dst=path)
        return f"Successfully wrote {len(content_bytes)} bytes to {path} in Daytona sandbox."

    def read_file(self, path: str, max_lines: int = 150) -> str:
        sandbox = self.get_or_create_sandbox()
        file_bytes = sandbox.fs.download_file(path)
        if file_bytes is None:
            return f"Error: File '{path}' not found in Daytona sandbox."

        text = file_bytes.decode("utf-8", errors="replace")
        lines = text.splitlines()
        if len(lines) > max_lines:
            truncated = "\n".join(lines[:max_lines])
            return f"{truncated}\n\n... [Truncated: showing first {max_lines} of {len(lines)} lines]"
        return text

    def list_files(self, path: str = ".") -> str:
        sandbox = self.get_or_create_sandbox()
        files = sandbox.fs.list_files(path=path)
        if not files:
            return f"Directory '{path}' is empty or not found."

        summary = []
        for f in files:
            is_dir = getattr(f, "is_dir", False)
            kind = "DIR " if is_dir else "FILE"
            name = getattr(f, "name", str(f))
            size = getattr(f, "size", 0)
            summary.append(f"[{kind}] {name} ({size} bytes)")
        return "\n".join(summary)

    def delete_active_sandbox(self) -> str:
        if self._active_sandbox is not None:
            try:
                self._active_sandbox.delete()
                sandbox_id = getattr(self._active_sandbox, "id", "active")
                self._active_sandbox = None
                return f"Daytona sandbox '{sandbox_id}' successfully deleted."
            except Exception as e:
                return f"Error deleting Daytona sandbox: {str(e)}"
        return "No active Daytona sandbox to delete."


# LangChain Tool Definitions for DeepAgents and SubAgents


@tool
def daytona_execute_command(
    command: str, cwd: Optional[str] = None, timeout: int = 300
) -> str:
    """Execute a bash command inside the remote Daytona cloud sandbox.

    Use this to install tools (apt, conda, pip), compile software, run docking simulations (vina, smina, etc.), or run bash scripts.

    Args:
        command: The shell command to execute.
        cwd: Optional working directory path inside the sandbox.
        timeout: Execution timeout in seconds (default: 300).
    """
    try:
        manager = DaytonaManager.get_instance()
        return manager.execute_command(command=command, cwd=cwd, timeout=timeout)
    except Exception as e:
        return f"Daytona execute error: {str(e)}"


@tool
def daytona_run_python(code: str) -> str:
    """Run a Python script or snippet inside the remote Daytona sandbox and return its stdout/stderr.

    Args:
        code: The Python source code to execute.
    """
    try:
        manager = DaytonaManager.get_instance()
        return manager.run_python_code(code=code)
    except Exception as e:
        return f"Daytona python error: {str(e)}"


@tool
def daytona_write_file(path: str, content: str) -> str:
    """Write or upload a file into the remote Daytona cloud sandbox.

    Use this to save configuration files (e.g. vina config.txt), Python scripts, ligand coordinates, or protein structures into the sandbox.

    Args:
        path: Destination path in the sandbox (e.g. '/root/docking/config.txt').
        content: The text content of the file.
    """
    try:
        manager = DaytonaManager.get_instance()
        return manager.write_file(path=path, content=content)
    except Exception as e:
        return f"Daytona write file error: {str(e)}"


@tool
def daytona_read_file(path: str, max_lines: int = 150) -> str:
    """Read file content from the remote Daytona cloud sandbox.

    Use this to inspect docking log outputs, affinity scores, PDBQT files, or experiment summaries generated in the sandbox.

    Args:
        path: Absolute or relative path of the file in the sandbox.
        max_lines: Maximum lines to display before truncation (default: 150).
    """
    try:
        manager = DaytonaManager.get_instance()
        return manager.read_file(path=path, max_lines=max_lines)
    except Exception as e:
        return f"Daytona read file error: {str(e)}"


@tool
def daytona_list_files(path: str = ".") -> str:
    """List files and folders in a directory inside the remote Daytona sandbox.

    Args:
        path: Path in the sandbox to list (default: current directory '.').
    """
    try:
        manager = DaytonaManager.get_instance()
        return manager.list_files(path=path)
    except Exception as e:
        return f"Daytona list files error: {str(e)}"


@tool
def daytona_cleanup_sandbox() -> str:
    """Tear down and delete the active Daytona sandbox workspace when experiments are complete."""
    try:
        manager = DaytonaManager.get_instance()
        return manager.delete_active_sandbox()
    except Exception as e:
        return f"Daytona cleanup error: {str(e)}"

