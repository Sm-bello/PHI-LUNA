# Source Code

The `src/` directory will contain reusable PHI-LUNA Python packages and model implementations.

Recommended conventions:
- Keep scientific calculations separate from plotting and user-interface code.
- Use explicit units and document conversions.
- Validate inputs and fail loudly on invalid states.
- Keep model assumptions visible in configuration or documentation.
- Add tests for conservation, limiting cases, and numerical behaviour.
- Avoid embedding machine-specific paths or credentials.
