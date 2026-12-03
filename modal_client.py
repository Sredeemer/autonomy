import os
from dotenv import load_dotenv
from openai import OpenAI

load_dotenv()

raw_client = OpenAI(
    base_url=os.getenv(
        "MODAL_BASE_URL",
        "https://<your-modal-workspace>--ep-antibody-design-server.us-west.modal.direct/v1",
    ),
    api_key=f"{os.environ['MODAL_PROXY_TOKEN_ID']}.{os.environ['MODAL_PROXY_TOKEN_SECRET']}",
)

# Prevent LangSmith EnvAddressError when both Agent ID and Project are present
if os.getenv("LANGSMITH_AGENT_ID"):
    os.environ.pop("LANGSMITH_PROJECT", None)
    os.environ.pop("LANGCHAIN_PROJECT", None)

# Enable LangSmith tracing wrapper if enabled
tracing_active = os.getenv("LANGSMITH_TRACING", "").lower() in ("true", "1") or os.getenv("LANGCHAIN_TRACING_V2", "").lower() in ("true", "1")
if tracing_active:
    try:
        from langsmith.wrappers import wrap_openai
        client = wrap_openai(raw_client)
    except ImportError:
        client = raw_client
else:
    client = raw_client


def main():
    stream = client.chat.completions.create(
        model="deepseek-ai/DeepSeek-V4.1-Flash",
        messages=[
            {
                "role": "system",
                "content": "You are a concise technical assistant.",
            },
            {
                "role": "user",
                "content": "What is the weather in Paris?",
            },
        ],
        temperature=0.3,
        max_tokens=2048,
        top_p=0.9,
        stream=True,
        tools=[
            {
                "type": "function",
                "function": {
                    "name": "get_weather",
                    "description": "Get the current weather for a city.",
                    "parameters": {
                        "type": "object",
                        "properties": {"city": {"type": "string"}},
                        "required": ["city"],
                    },
                },
            },
        ],
        tool_choice="auto",
        extra_body={"reasoning_effort": "high"},
    )

    for chunk in stream:
        delta = chunk.choices[0].delta.content
        if delta:
            print(delta, end="", flush=True)
    print()


if __name__ == "__main__":
    main()

