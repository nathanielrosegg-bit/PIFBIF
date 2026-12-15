# PIFBIF Agent Guide

## Purpose

PIFBIF is a holistic systems biology protein and metabolism data accumulation and sorting platform focused on and providing data for:

- sequence analysis
- structure prediction
- interaction prediction
- plugin-based workflows
- gathering data traced with literature citation
- Machine learning
- structural evolution and function

## Core Principles

- Never write temporary files outside cache/
- Export all user-facing outputs to exports/
- Plugins must inherit BasePlugin
- No Slurm assumptions
- Conda-only deployment
- FAIR = Findable, Accessible, Interoperable, Reusable
- work serially and use compaction to keep working without going idle

## Hardware Assumptions

- L40S 48GB GPU
- Linux
- CUDA available
- Single node

## Testing

Run:

pytest tests/

before committing.

## Entry Point

Primary package:

pifbif/

Main configuration:

pifbif/config.py
