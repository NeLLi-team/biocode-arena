"""Builder credit helpers and panel tags for local evaluation."""

from collections.abc import Iterable

GENECALLING_TAGS = {
    "isolates": {"isolates"},
    "metagenomes": {"contigs", "short-fragments", "metagenome"},
}
RETIRED_REASON = "builder is not eligible for listing"


def genecalling_panel(
    task: str, core_names: Iterable[str], datasets: dict
) -> list[str]:
    """Select one ranked standard-code panel using registered dataset tags."""
    selected = []
    for name in core_names:
        tags = datasets[name].get("tags", ())
        if "standard-code" in tags and GENECALLING_TAGS[task].intersection(tags):
            selected.append(name)
    if not selected:
        raise ValueError(f"no ranked datasets for genecalling_task={task!r}")
    return selected


def builder_credits(agent: dict, fallback: list) -> list:
    """Select explicit credits, self-reported builders, or the recorded model."""
    if agent.get("actual_authors"):
        return agent["actual_authors"]
    if agent.get("provenance") == "self-reported" and agent.get("builders"):
        return agent["builders"]
    if agent.get("model"):
        return [{"model": agent["model"], "effort": agent.get("reasoning_effort")}]
    return fallback


def builder_models(authors: list) -> set[str]:
    """Return individual builder IDs from credits."""
    return {
        model.strip().casefold()
        for author in authors
        if isinstance(author, dict) and author.get("role", "builder") == "builder"
        if isinstance(author.get("model"), str)
        for model in author["model"].split("+")
    }


def retired_builder(agent: dict) -> bool:
    """Local harness does not maintain a retired-builder list."""
    _ = agent
    return False
