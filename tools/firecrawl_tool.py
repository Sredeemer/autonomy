import os
from typing import Optional
from dotenv import load_dotenv
from firecrawl import Firecrawl
from langchain_core.tools import tool

load_dotenv()


def get_firecrawl_client() -> Firecrawl:
    api_key = os.getenv("FIRECRAWL_API_KEY")
    if not api_key:
        raise ValueError("FIRECRAWL_API_KEY environment variable is not set.")
    return Firecrawl(api_key=api_key)


@tool
def internet_search(query: str, limit: int = 5) -> str:
    """Use this to run an internet search for a given query.

    Returns relevant search results with title, link, and summary description.

    Args:
        query: The search query string.
        limit: Maximum number of search results to retrieve (default: 5).
    """
    try:
        client = get_firecrawl_client()
        response = client.search(query=query, limit=limit)

        results = []
        web_items = getattr(response, "web", None) or []
        for idx, item in enumerate(web_items, 1):
            if isinstance(item, dict):
                title = item.get("title", "No Title")
                url = item.get("url", "")
                desc = item.get("description", "")
            else:
                title = getattr(item, "title", "No Title")
                url = getattr(item, "url", "")
                desc = getattr(item, "description", "")
            results.append(f"{idx}. {title}\n   URL: {url}\n   Summary: {desc}")

        if not results:
            return f"No results found for query: '{query}'"

        return f"Found {len(results)} results for '{query}':\n\n" + "\n\n".join(results)
    except Exception as e:
        return f"Error executing Firecrawl internet search: {str(e)}"


@tool
def scrape_webpage(url: str) -> str:
    """Scrapes full markdown content of a specific web URL.

    Args:
        url: The web page URL to scrape.
    """
    try:
        client = get_firecrawl_client()
        result = client.scrape(url=url)
        markdown = getattr(result, "markdown", None) or str(result)
        # Limit returned length to prevent context explosion
        if len(markdown) > 8000:
            markdown = markdown[:8000] + "\n\n...[Content truncated for length]"
        return markdown
    except Exception as e:
        return f"Error scraping web page {url}: {str(e)}"

