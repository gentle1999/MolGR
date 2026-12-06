"""Write per-module pytest counts and cumulative test time to a GitHub job summary."""

from collections import Counter, defaultdict
from xml.etree import ElementTree


def main():
    report = ElementTree.parse("pytest-results.xml")
    counts = defaultdict(Counter)
    seconds = Counter()
    for case in report.iter("testcase"):
        # pytest classnames include optional TestClass components after the module.
        parts = case.get("classname", "").split(".")
        module = next((part for part in parts if part.startswith("test_")), "collection")
        counts[module]["items"] += 1
        counts[module]["skipped"] += case.find("skipped") is not None
        counts[module]["failed"] += (
            case.find("failure") is not None or case.find("error") is not None
        )
        seconds[module] += float(case.get("time", 0))

    print("### Pytest module timings\n")
    print("Seconds include fixture setup, test calls and teardown.\n")
    print("| Module | Items | Skipped | Failed/errors | Seconds |")
    print("| --- | ---: | ---: | ---: | ---: |")
    total = sum(counts.values(), Counter())
    print(
        f"| **Total** | {total['items']} | {total['skipped']} | {total['failed']} | {sum(seconds.values()):.3f} |"
    )
    for module, duration in seconds.most_common():
        row = counts[module]
        print(
            f"| `{module}.py` | {row['items']} | {row['skipped']} | {row['failed']} | {duration:.3f} |",
        )


if __name__ == "__main__":
    main()
