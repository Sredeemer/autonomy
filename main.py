import sys
from modal_client import main as run_modal
from agent import DEFAULT_OPTIMIZATION_QUERY, run_agent


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "modal":
        print("Running Modal OpenAI client test...")
        run_modal()
    elif len(sys.argv) > 1:
        query = " ".join(sys.argv[1:])
        run_agent(query)
    else:
        run_agent(DEFAULT_OPTIMIZATION_QUERY)


if __name__ == "__main__":
    main()
