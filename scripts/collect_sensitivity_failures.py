"""Collect failure diagnostics without including expression matrices."""
import argparse
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-root', required=True)
    parser.add_argument('--output', default='sensitivity_failure_details.txt')
    parser.add_argument('--tail-lines', type=int, default=120)
    args = parser.parse_args()
    root = Path(args.output_root).resolve()
    if not root.is_dir():
        parser.error(f'Output root does not exist: {root}')
    parts, count = [], 0
    for status_file in sorted(root.rglob('run_status.json')):
        status = json.loads(status_file.read_text(encoding='utf-8'))
        if status.get('status') == 'success':
            continue
        count += 1
        folder = status_file.parent
        parts.extend([f'\nFAILED RUN: {folder}', status_file.read_text(encoding='utf-8')])
        for name in ('experiment_config.json', 'command.json', 'method_resource_usage.tsv'):
            path = folder / name
            if path.is_file():
                parts.extend([f'\nFILE: {path}', path.read_text(encoding='utf-8-sig', errors='replace')])
        logs = sorted(folder.rglob('*.log'))
        for log in logs:
            from collections import deque
            with log.open(encoding='utf-8', errors='replace') as handle:
                tail = ''.join(deque(handle, maxlen=max(1, args.tail_lines)))
            parts.extend([f'\nLOG TAIL: {log}', tail])
    destination = Path(args.output).resolve()
    destination.write_text(f'Failed/incomplete runs: {count}\n' + '\n'.join(parts), encoding='utf-8')
    print(f'Collected {count} failed/incomplete runs: {destination}')


if __name__ == '__main__':
    main()
