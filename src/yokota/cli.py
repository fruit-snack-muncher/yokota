"""Command-line entry point."""

from yokota import hello


def main() -> None:
    """Print the project's greeting."""
    print(hello())


if __name__ == "__main__":
    main()
