# See LICENSE file for copyright and license details.
using JuliaFormatter

# We set the indent to 16 to have 16 blanks for each indentation level,
# which is easily detected by unexpand(1). We don't want to set it
# lower as we do not want to unexpand any blanks used for alignment,
# which is desired.
#
# Each line should contain at most 85 characters. We use a heuristic
# for the common case of 2 indentation levels to expand it by the
# difference of the common tab (8 characters) and the set indent value
# such that our large value for indent does not yield short lines.
format_file(
	ARGS[1];
	align_assignment = true,
	align_conditional = true,
	align_matrix = true,
	align_pair_arrow = true,
	align_struct_field = true,
	always_for_in = true,
	always_use_return = true,
	annotate_untyped_fields_with_any = true,
	conditional_to_if = true,
	disallow_single_arg_nesting = true,
	enforce_triplequoted_docstrings = true,
	for_in_replacement = "in",
	force_long_function_def = true,
	format_docstrings = true,
	import_to_using = true,
	indent = 16,
	indent_binary_continuations = true,
	indent_submodule = true,
	join_lines_based_on_source = false,
	long_to_short_function_def = false,
	margin = 85 + 2 * (16 - 8),
	max_iterations = 1,
	normalize_line_endings = "unix",
	pipe_to_function_call = true,
	preserve_single_line_blocks = false,
	remove_extra_newlines = true,
	separate_kwargs_with_semicolon = true,
	short_circuit_to_if = true,
	short_to_long_function_def = true,
	surround_whereop_typeparameters = true,
	trailing_comma = true,
	trailing_zero = true,
	transform_syntax_in_macros = true,
	variable_call_indent = [],
	whitespace_in_kwargs = true,
	whitespace_ops_in_indices = true,
	whitespace_typedefs = true,
	yas_style_nesting = false,
)
