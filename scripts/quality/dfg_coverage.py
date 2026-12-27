"""Compute reaching definitions and def-use chains for function-local AST bindings."""

from __future__ import annotations

import argparse
import ast
import json
from collections import defaultdict, deque
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal, TypeAlias, cast

Function: TypeAlias = ast.FunctionDef | ast.AsyncFunctionDef
Frontier: TypeAlias = set[int]
Kind: TypeAlias = Literal["define", "use", "delete"]


@dataclass(frozen=True, order=True)
class Site:
    name: str
    line: int
    column: int
    #: True when this definition binds an imported name. Kept out of the equality and
    #: ordering key so a Site stays comparable by position alone, which the graph
    #: relies on; `compare=False` is what makes that safe.
    is_import: bool = field(default=False, compare=False)
    #: True when this definition binds a function parameter. Kept out of the equality
    #: and ordering key for the same reason as `is_import`.
    is_parameter: bool = field(default=False, compare=False)

    def as_json(self) -> dict[str, str | int | bool]:
        return {
            "name": self.name,
            "line": self.line,
            "column": self.column,
            "is_import": self.is_import,
            "is_parameter": self.is_parameter,
        }

    @property
    def is_deliberately_unused(self) -> bool:
        """A parameter the author named to say they will not read it.

        Only parameters qualify. A local `_scratch = compute()` that nothing reads is a
        real dead store: the author chose both the name and the statement, and deleting
        the statement is an available fix. A parameter's name and its presence are
        forced by the caller -- a `requests` response hook must accept `**kwargs` -- so
        there is no edit that both keeps the code correct and silences the warning.
        Prefixing with an underscore is how Python says so, and it is the convention
        ruff's own `dummy-variable-rgx` encodes.
        """
        return self.is_parameter and self.name.startswith("_")


#: Names bound by the language or by convention rather than chosen by the author.
#: An unread `self` or `cls` is not a defect and has no available fix.
EXCLUDED_FROM_DEAD_STORES: frozenset[str] = frozenset({"_", "self", "cls"})


def _is_tracked(site: Site) -> bool:
    """Whether this definition is one the all-defs score should judge.

    The same predicate gates the dead-store set and the denominator of the score, so an
    excluded definition cannot quietly depress the percentage while being absent from
    the list of findings that would explain it.
    """
    return (
        site.name not in EXCLUDED_FROM_DEAD_STORES
        and not site.is_import
        and not site.is_deliberately_unused
    )


State: TypeAlias = dict[str, set[Site | None]]


@dataclass(frozen=True)
class Access:
    kind: Kind
    key: str
    site: Site


@dataclass
class Node:
    access: Access | None = None
    successors: Frontier = field(default_factory=set)


@dataclass(frozen=True)
class Targets:
    stop: int
    error: int
    leave_loop: int
    repeat_loop: int


class Graph:
    """Lower structured statements to a graph with separate normal and abrupt edges."""

    def __init__(self, function: Function | ast.Lambda) -> None:
        self.nodes: list[Node] = [Node()]
        self.locals: set[str] = set()
        self.external: set[str] = set()
        self.globals: set[str] = set()
        self.captures: dict[Site, set[str]] = {}
        self.scopes: list[dict[str, str]] = []
        self.error_target: int | None = None
        stop = self.node(set())
        targets = Targets(stop, stop, stop, stop)
        args = function.args
        parameters = [*args.posonlyargs, *args.args, *args.kwonlyargs]
        parameters.extend(arg for arg in (args.vararg, args.kwarg) if arg is not None)
        ends = {0}
        for arg in parameters:
            ends = self.access("define", arg.arg, arg, ends)
        # A lambda's body is one expression, not a statement list.  Wrapping it in a
        # Return lets the identical machinery analyse it, so lambda captures and
        # nested-def captures cannot drift apart.
        body = (
            [ast.copy_location(ast.Return(value=function.body), function)]
            if isinstance(function, ast.Lambda)
            else function.body
        )
        self.connect(self.block(body, ends, targets), stop)

    def free_reads(self) -> set[str]:
        local_keys = self.locals - self.external
        return {
            access.key
            for node in self.nodes
            if (access := node.access) is not None
            and access.kind == "use"
            and access.key not in local_keys
            and access.key not in self.globals
        }

    def connect(self, ends: Frontier, target: int) -> None:
        for source in ends:
            self.nodes[source].successors.add(target)

    def node(self, ends: Frontier, access: Access | None = None) -> int:
        index = len(self.nodes)
        self.nodes.append(Node(access))
        self.connect(ends, index)
        return index

    def access(
        self,
        kind: Kind,
        name: str,
        syntax: ast.expr | ast.stmt | ast.arg | ast.alias | ast.excepthandler | ast.pattern,
        ends: Frontier,
        *,
        enclosing: bool = False,
    ) -> Frontier:
        key = name
        if not enclosing:
            key = next((scope[name] for scope in reversed(self.scopes) if name in scope), name)
        if kind != "use":
            self.locals.add(key)
        # ast.alias is the node type for an imported name, which is how an import
        # binding is told apart from an ordinary assignment at the point of record.
        site = Site(
            name,
            syntax.lineno,
            syntax.col_offset,
            isinstance(syntax, ast.alias),
            isinstance(syntax, ast.arg),
        )
        return {self.node(ends, Access(kind, key, site))}

    def expressions(self, expressions: Sequence[ast.AST | None], ends: Frontier) -> Frontier:
        for expression in expressions:
            ends = self.expression(expression, ends)
        return ends

    def expression(self, expression: ast.AST | None, ends: Frontier) -> Frontier:  # noqa: PLR0911
        match expression:
            case None:
                return ends
            case ast.Name(id=name, ctx=ast.Load()):
                return self.access("use", name, expression, ends)
            case ast.NamedExpr(target=ast.Name(id=name) as target, value=assigned):
                return self.access(
                    "define", name, target, self.expression(assigned, ends), enclosing=True
                )
            case ast.IfExp(test=test, body=yes, orelse=no):
                when_true, when_false = self.condition(test, ends)
                return self.expression(yes, when_true) | self.expression(no, when_false)
            case ast.BoolOp():
                when_true, when_false = self.condition(expression, ends)
                return when_true | when_false
            case ast.Compare(left=left, comparators=comparators):
                branch = self.expression(left, ends)
                exits = set()
                for comparator in comparators:
                    branch = self.expression(comparator, branch)
                    exits.update(branch)
                return exits
            case ast.ListComp() | ast.SetComp() | ast.DictComp() | ast.GeneratorExp():
                return self.comprehension(expression, ends)
            case ast.Lambda() as closure:
                # Defaults are evaluated where the lambda is written.
                ends = self.expressions([*closure.args.defaults, *closure.args.kw_defaults], ends)
                # Every name the body captures is a genuine read of the enclosing
                # binding: the closure holds a reference to it.  Not counting them
                # reported each captured variable as a dead store -- the very
                # inconsistency a nested `def` already avoids through `captures`.
                #
                # A lambda has no name to hang a deferred capture on, and in practice
                # it is consumed where it is written (``key=``, ``map``, ``filter``).
                # So the reads are attributed here.  For a lambda that is stored and
                # never called this over-counts a read and so loses a true-positive
                # dead store; reporting a live variable as dead is the worse error of
                # the two, because it drives someone to delete working code.
                # Named `captured`, not `key`: the ast.Dict branch below binds `key`
                # to an `ast.expr`, and reusing one name for two types in the same
                # function makes this very analyser's job harder as well as mypy's.
                for captured in sorted(Graph(closure).free_reads()):
                    ends = self.access("use", captured, closure, ends)
                return ends
            case ast.Dict(keys=keys, values=values):
                for key, value in zip(keys, values, strict=True):
                    ends = self.expressions([key, value], ends)
                return ends
            case _:
                evaluated = self.expressions(list(ast.iter_child_nodes(expression)), ends)
                may_raise = isinstance(
                    expression, (ast.Call, ast.Attribute, ast.Subscript, ast.BinOp, ast.UnaryOp)
                )
                if may_raise and self.error_target is not None:
                    self.connect(evaluated, self.error_target)
                return evaluated

    def condition(self, test: ast.expr, ends: Frontier) -> tuple[Frontier, Frontier]:
        """Keep the bindings made by short-circuit tests on their corresponding edges."""
        match test:
            case ast.Constant(value=value):
                return (ends, set()) if value else (set(), ends)
            case ast.UnaryOp(op=ast.Not(), operand=operand):
                when_true, when_false = self.condition(operand, ends)
                return when_false, when_true
            case ast.BoolOp(op=ast.And(), values=values):
                falses: Frontier = set()
                for operand in values:
                    ends, failed = self.condition(operand, ends)
                    falses.update(failed)
                return ends, falses
            case ast.BoolOp(op=ast.Or(), values=values):
                truths: Frontier = set()
                for operand in values:
                    passed, ends = self.condition(operand, ends)
                    truths.update(passed)
                return truths, ends
            case _:
                evaluated = self.expression(test, ends)
                return evaluated, evaluated

    def target(self, target: ast.expr, ends: Frontier, *, kind: Kind = "define") -> Frontier:
        match target:
            case ast.Name(id=name):
                return self.access(kind, name, target, ends)
            case ast.Tuple(elts=elements) | ast.List(elts=elements):
                for element in elements:
                    ends = self.target(element, ends, kind=kind)
                return ends
            case ast.Starred(value=value):
                return self.target(value, ends, kind=kind)
            case _:
                return self.expression(target, ends)

    def comprehension(
        self,
        expression: ast.ListComp | ast.SetComp | ast.DictComp | ast.GeneratorExp,
        ends: Frontier,
    ) -> Frontier:
        first, *rest = expression.generators
        outer_iterable = self.expression(first.iter, ends)
        shadow = {
            name.id: f"{expression.lineno}:{expression.col_offset}:{name.id}"
            for generator in expression.generators
            for name in ast.walk(generator.target)
            if isinstance(name, ast.Name) and isinstance(name.ctx, ast.Store)
        }
        self.scopes.append(shadow)
        if isinstance(expression, ast.DictComp):
            values = [expression.key, expression.value]
        else:
            values = [expression.elt]

        def clause(index: int, inputs: Frontier) -> Frontier:
            generator = expression.generators[index]
            ready = inputs if index == 0 else self.expression(generator.iter, inputs)
            head = self.node(ready)
            active = self.target(generator.target, {head})
            for condition in generator.ifs:
                active, rejected = self.condition(condition, active)
                self.connect(rejected, head)
            following = (
                self.expressions(values, active)
                if index == len(rest)
                else clause(index + 1, active)
            )
            self.connect(following, head)
            return {head}

        finished = clause(0, outer_iterable)
        self.scopes.pop()
        return finished

    def block(self, statements: Sequence[ast.stmt], ends: Frontier, targets: Targets) -> Frontier:
        previous_error_target = self.error_target
        self.error_target = targets.error
        for statement in statements:
            ends = self.statement(statement, ends, targets)
        self.error_target = previous_error_target
        return ends

    def statement(  # noqa: PLR0911
        self, statement: ast.stmt, ends: Frontier, targets: Targets
    ) -> Frontier:
        match statement:
            case ast.Assign(targets=bindings, value=value):
                ends = self.expression(value, ends)
                for binding in bindings:
                    ends = self.target(binding, ends)
                return ends
            case ast.AnnAssign(target=target, value=value):
                if value is None and isinstance(target, ast.Name):
                    self.locals.add(target.id)
                    return ends
                return self.target(target, self.expression(value, ends))
            case ast.AugAssign(target=target, value=value):
                ends = self.target(target, ends, kind="use")
                ends = self.expression(value, ends)
                return self.target(target, ends) if isinstance(target, ast.Name) else ends
            case ast.Delete(targets=bindings):
                for binding in bindings:
                    ends = self.target(binding, ends, kind="use")
                    ends = self.target(binding, ends, kind="delete")
                return ends
            case ast.Global(names=names):
                self.globals.update(names)
                self.external.update(names)
                return ends
            case ast.Nonlocal(names=names):
                self.external.update(names)
                return ends
            case ast.Import(names=aliases) | ast.ImportFrom(names=aliases):
                for alias in aliases:
                    ends = self.access(
                        "define", alias.asname or alias.name.split(".")[0], alias, ends
                    )
                return ends
            case ast.FunctionDef() | ast.AsyncFunctionDef() | ast.ClassDef():
                return self.nested_definition(statement, ends)
            case ast.If(test=test, body=yes, orelse=no):
                when_true, when_false = self.condition(test, ends)
                return self.block(yes, when_true, targets) | self.block(no, when_false, targets)
            case ast.Assert(test=test, msg=message):
                success, failure = self.condition(test, ends)
                self.connect(self.expression(message, failure), targets.error)
                return success
            case ast.For() | ast.AsyncFor() | ast.While():
                return self.loop(statement, ends, targets)
            case ast.Break():
                self.connect(ends, targets.leave_loop)
                return set()
            case ast.Continue():
                self.connect(ends, targets.repeat_loop)
                return set()
            case ast.Return(value=returned):
                self.connect(self.expression(returned, ends), targets.stop)
                return set()
            case ast.Raise(exc=exc, cause=cause):
                self.connect(self.expressions([exc, cause], ends), targets.error)
                return set()
            case ast.With(items=items, body=body) | ast.AsyncWith(items=items, body=body):
                for item in items:
                    ends = self.expression(item.context_expr, ends)
                    if item.optional_vars is not None:
                        ends = self.target(item.optional_vars, ends)
                return self.block(body, ends, targets)
            case ast.Try(body=body, handlers=handlers, orelse=otherwise, finalbody=final):
                return self.try_statement(body, handlers, otherwise, final, ends, targets)
            case _ if type(statement).__name__ == "TryStar":
                # Python 3.11 adds exception-group handlers with the same AST fields as Try.
                group = cast(ast.Try, statement)
                return self.try_statement(
                    group.body, group.handlers, group.orelse, group.finalbody, ends, targets
                )
            case ast.Match(subject=subject, cases=cases):
                return self.match_cases(subject, cases, ends, targets)
            case _:
                return self.expressions(list(ast.iter_child_nodes(statement)), ends)

    def nested_definition(self, definition: Function | ast.ClassDef, ends: Frontier) -> Frontier:
        ends = self.expressions(definition.decorator_list, ends)
        if isinstance(definition, ast.ClassDef):
            ends = self.expressions([*definition.bases, *definition.keywords], ends)
        else:
            ends = self.expressions([*definition.args.defaults, *definition.args.kw_defaults], ends)
            site = Site(definition.name, definition.lineno, definition.col_offset)
            self.captures[site] = Graph(definition).free_reads()
        return self.access("define", definition.name, definition, ends)

    def loop(
        self, statement: ast.For | ast.AsyncFor | ast.While, ends: Frontier, targets: Targets
    ) -> Frontier:
        after = self.node(set())
        if isinstance(statement, ast.While):
            head = self.node(ends)
            entry, exhausted = self.condition(statement.test, {head})
        else:
            head = self.node(self.expression(statement.iter, ends))
            entry = self.target(statement.target, {head})
            exhausted = {head}
        inside = Targets(targets.stop, targets.error, after, head)
        self.connect(self.block(statement.body, entry, inside), head)
        self.connect(self.block(statement.orelse, exhausted, targets), after)
        return {after}

    def try_statement(
        self,
        body: list[ast.stmt],
        handlers: list[ast.ExceptHandler],
        otherwise: list[ast.stmt],
        final: list[ast.stmt],
        ends: Frontier,
        targets: Targets,
    ) -> Frontier:
        def route(destination: int) -> int:
            if not final:
                return destination
            entry = self.node(set())
            self.connect(self.block(final, {entry}, targets), destination)
            return entry

        finished = self.node(set())
        normal = route(finished)
        abrupt = Targets(
            route(targets.stop),
            route(targets.error),
            route(targets.leave_loop),
            route(targets.repeat_loop),
        )
        dispatch = self.node(set())
        protected = Targets(abrupt.stop, dispatch, abrupt.leave_loop, abrupt.repeat_loop)
        successful = self.block(body, ends, protected)
        self.connect(self.block(otherwise, successful, abrupt), normal)
        self.connect({dispatch}, abrupt.error)
        for handler in handlers:
            entry = self.expression(handler.type, {dispatch})
            name = handler.name
            if name is None:
                self.connect(self.block(handler.body, entry, abrupt), normal)
                continue
            entry = self.access("define", name, handler, entry)

            def clear(destination: int, name: str, handler: ast.ExceptHandler) -> int:
                cleanup = self.access("delete", name, handler, set())
                self.connect(cleanup, destination)
                return next(iter(cleanup))

            self.connect(
                self.block(
                    handler.body,
                    entry,
                    Targets(
                        *(
                            clear(destination, name, handler)
                            for destination in (
                                abrupt.stop,
                                abrupt.error,
                                abrupt.leave_loop,
                                abrupt.repeat_loop,
                            )
                        )
                    ),
                ),
                clear(normal, name, handler),
            )
        return {finished}

    def match_cases(
        self, subject: ast.expr, cases: list[ast.match_case], ends: Frontier, targets: Targets
    ) -> Frontier:
        next_case = self.expression(subject, ends)
        finished: Frontier = set()
        for case in cases:
            matched = next_case
            for pattern in ast.walk(case.pattern):
                match pattern:
                    case ast.MatchValue(value=value) | ast.MatchClass(cls=value):
                        matched = self.expression(value, matched)
                    case (
                        ast.MatchAs(name=str(name))
                        | ast.MatchStar(name=str(name))
                        | ast.MatchMapping(rest=str(name))
                    ):
                        matched = self.access("define", name, pattern, matched)
            unguarded_wildcard = (
                isinstance(case.pattern, ast.MatchAs) and case.pattern.pattern is None
            )
            guarded = self.expression(case.guard, matched)
            finished.update(self.block(case.body, guarded, targets))
            if unguarded_wildcard:
                next_case = set()
            if case.guard is not None:
                next_case |= guarded
        return finished | next_case


def reaching_definitions(graph: Graph) -> tuple[dict[Site, set[Site]], set[Site]]:
    """Propagate may-reach sets including an explicit undefined binding at joins."""
    keys = graph.locals - graph.external
    incoming: dict[int, State] = {0: {key: {None} for key in keys}}
    queue = deque([0])
    chains: dict[Site, set[Site]] = defaultdict(set)
    undefined: set[Site] = set()
    while queue:
        index = queue.popleft()
        node = graph.nodes[index]
        state = incoming[index]
        access = node.access
        if access is not None and access.key in keys:
            if access.kind == "use":
                for definition in state[access.key]:
                    if definition is None:
                        undefined.add(access.site)
                    else:
                        chains[definition].add(access.site)
                        for key in graph.captures.get(definition, set()) & keys:
                            capture = Site(key, access.site.line, access.site.column)
                            for binding in state[key] - {None}:
                                if binding is not None:
                                    chains[binding].add(capture)
            else:
                binding = None if access.kind == "delete" else access.site
                if binding is not None:
                    chains.setdefault(binding, set())
                state = {**state, access.key: {binding}}
        for successor in node.successors:
            previous = incoming.get(successor)
            merged = (
                state if previous is None else {key: previous[key] | state[key] for key in keys}
            )
            if merged != previous:
                incoming[successor] = merged
                queue.append(successor)
    return dict(chains), undefined


@dataclass(frozen=True)
class Report:
    function: str
    line: int
    chains: dict[Site, set[Site]]
    use_before_def: set[Site]

    @property
    def dead_stores(self) -> set[Site]:
        """Definitions that no path ever reads.

        Three kinds of definition are excluded, because flagging them produces false
        positives that train readers to ignore this report:

        ``_``
            The conventional throwaway name. Discarding is its purpose.

        ``_``-prefixed parameters
            A parameter the author named to disclaim. See
            :attr:`Site.is_deliberately_unused` for why parameters and only parameters
            get this.

        ``self`` / ``cls``
            Bound by the method protocol, not by the author. A ``@classmethod``
            validator that never touches ``cls`` is correct Python, not a defect, and
            there is no edit that would silence the warning.

        Imports
            ``import x`` inside a function is frequently an existence probe or a
            registration side effect -- ``_require_rdkit`` imports rdkit purely to turn
            a later, more confusing failure into an early, clear one. Ruff's F401
            already covers genuinely unused module-level imports, with the nuance to
            tell the cases apart.
        """
        return {site for site, uses in self.chains.items() if not uses and _is_tracked(site)}

    @property
    def all_defs_coverage(self) -> float:
        tracked = {site for site in self.chains if _is_tracked(site)}
        return len(tracked - self.dead_stores) / len(tracked) if tracked else 1.0

    def as_json(self) -> dict[str, object]:
        return {
            "function": self.function,
            "line": self.line,
            "all_defs_coverage": self.all_defs_coverage,
            "def_use_chains": [
                {"definition": site.as_json(), "uses": [use.as_json() for use in sorted(uses)]}
                for site, uses in sorted(self.chains.items())
            ],
            "dead_stores": [site.as_json() for site in sorted(self.dead_stores)],
            "use_before_def": [site.as_json() for site in sorted(self.use_before_def)],
        }


def analyse_source(source: str, filename: str = "<source>") -> list[Report]:
    """Include each nested function independently and qualify its reported name."""
    reports: list[Report] = []

    def visit(node: ast.AST, prefix: str = "") -> None:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            prefix = f"{prefix}.{node.name}" if prefix else node.name
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            chains, undefined = reaching_definitions(Graph(node))
            reports.append(Report(prefix, node.lineno, chains, undefined))
        for child in ast.iter_child_nodes(node):
            visit(child, prefix)

    visit(ast.parse(source, filename=filename))
    return reports


def main(argv: Sequence[str] | None = None) -> int:
    """Keep stdout machine-readable and put the Rich summary on stderr."""
    from rich.console import Console
    from rich.table import Table

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, nargs="?", default=Path("src"))
    root = parser.parse_args(argv).source
    if not root.is_dir():
        parser.error(f"source directory does not exist: {root}")
    table = Table("File", "Function", "All defs", "Dead stores", "Use before def")
    results = []
    failed = False
    for path in sorted(root.rglob("*.py")):
        for report in analyse_source(path.read_text(encoding="utf-8-sig"), str(path)):
            filename = path.as_posix()
            results.append({"file": filename, **report.as_json()})
            table.add_row(
                filename,
                f"{report.function}:{report.line}",
                f"{report.all_defs_coverage:.1%}",
                str(len(report.dead_stores)),
                str(len(report.use_before_def)),
            )
            failed |= bool(report.dead_stores or report.use_before_def)
    print(json.dumps(results, indent=2))
    Console(stderr=True).print(table)
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
