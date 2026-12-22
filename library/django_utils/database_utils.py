"""
Raw-SQL helpers: queryset_to_sql and get_queryset_select_from_where_parts turn a QuerySet into SQL
text to embed in COPY / INSERT statements, dictfetchall / iter_db_results read
cursors, sql_delete_qs deletes by a queryset's WHERE without loading rows (dangerous - read it first),
postgres_arrays / postgres_array_quote format array literals, long_running_sql / get_active_backend_pids / signal_backends /
wait_for_backends_to_stop find and cancel other connections' running queries, query_was_cancelled tells a
cancel or statement_timeout apart from other OperationalErrors, pg_settings / get_pg_setting set
and read this connection's run-time settings, advisory_lock serialises work across connections, get_table_row_estimates / get_queryset_row_estimate give planner
row counts without scanning, and iter_ordered / iter_ordered_batches read a large ordered queryset (an export) a batch at a time
without a server-side cursor.
"""
import contextlib
import json
import logging
import time
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from datetime import timedelta
from itertools import batched, chain
from typing import Any, Generic, Optional, TypeVar

import psycopg
import sqlparse
from django.db import connection, models, transaction
from django.db.backends.postgresql.psycopg_any import mogrify

# 970: Added transaction wrapper due to Postgres hanging query
from django.db.models import QuerySet
from django.db.models.enums import IntegerChoices, TextChoices
from django.db.models.expressions import Col, Func, Value
from django.db.models.lookups import In
from django.db.models.query import ModelIterable
from django.db.models.sql.where import NothingNode
from django.db.utils import OperationalError

from library.cache import timed_cache
from library.constants import DAY_SECS

M = TypeVar('M', bound=models.Model)


@transaction.atomic
def run_sql(sql, params=None) -> tuple[Any, int]:
    with connection.cursor() as cursor:
        value = cursor.execute(sql, params)  # Remember it only accepts '%s' not %d etc.
        rowcount = cursor.rowcount
        return value, rowcount


@dataclass
class RunningQuery:
    pid: int
    duration: timedelta
    query: str
    state: str


def long_running_sql(min_age_in_seconds: int = 30) -> list[RunningQuery]:
    """ Non-idle connections to this database whose current query started more than min_age_in_seconds ago,
        longest first. Idle ones are pooled connections showing their last query, not running anything """
    sql = """
        SELECT pid, now() - query_start AS duration, query, state
        FROM pg_stat_activity
        WHERE datname = current_database() AND state <> 'idle' AND now() - query_start > interval %s
        ORDER BY duration DESC
    """
    with connection.cursor() as cursor:
        cursor.execute(sql, [f"{min_age_in_seconds} seconds"])
        return [RunningQuery(*row) for row in cursor.fetchall()]


def get_active_backend_pids(query_regex: str) -> list[int]:
    """ Other connections to this database currently running a query matching query_regex (case-insensitive) """
    sql = """
        SELECT pid FROM pg_stat_activity
        WHERE datname = current_database() AND pid <> pg_backend_pid() AND state = 'active' AND query ~* %s
    """
    with connection.cursor() as cursor:
        cursor.execute(sql, [query_regex])
        return [row[0] for row in cursor.fetchall()]


def signal_backends(pids: Iterable[int], terminate: bool = False) -> list[int]:
    """ pg_cancel_backend (stop the current query, keep the connection) or, with terminate, pg_terminate_backend
        (close the connection). Returns the pids Postgres signalled - it only signals, so a caller that needs the
        locks released must wait_for_backends_to_stop. Needs the same DB role as the backend (or superuser) """
    pids = list(pids)
    if not pids:
        return []
    pg_function = "pg_terminate_backend" if terminate else "pg_cancel_backend"
    with connection.cursor() as cursor:
        cursor.execute(f"SELECT pid FROM unnest(%s::int[]) AS pid WHERE {pg_function}(pid)", [pids])
        return [row[0] for row in cursor.fetchall()]


def wait_for_backends_to_stop(pids: Iterable[int], timeout_seconds: float) -> bool:
    """ Polls until none of pids is running a query, or timeout_seconds passes. Returns whether they all stopped """
    pids = list(pids)
    if not pids:
        return True

    sql = "SELECT count(*) FROM pg_stat_activity WHERE pid = ANY(%s) AND state = 'active'"
    deadline = time.monotonic() + timeout_seconds
    while True:
        with connection.cursor() as cursor:
            cursor.execute(sql, [pids])
            if not cursor.fetchone()[0]:
                return True
        if time.monotonic() >= deadline:
            logging.warning("Signalled backends (pids=%s) still running after %s seconds", pids, timeout_seconds)
            return False
        time.sleep(0.1)


def get_pg_setting(name: str) -> str:
    """ Current value of a Postgres run-time setting on this connection, as SHOW would print it """
    with connection.cursor() as cursor:
        cursor.execute("SELECT current_setting(%s)", [name])
        return cursor.fetchone()[0]


def _set_pg_settings(values: dict[str, str], local: bool):
    with connection.cursor() as cursor:
        for name, value in values.items():
            cursor.execute("SELECT set_config(%s, %s, %s)", [name, value, local])


@contextlib.contextmanager
def pg_settings(local: bool = False, **values):
    """ Set Postgres run-time settings (eg statement_timeout=5000, work_mem="4GB") on this connection for the
        block. A value of None leaves that setting alone.

        Session settings are put back to what they were on exit - connections are reused (CONN_MAX_AGE) and
        this may be nested inside another caller's settings. local=True is SET LOCAL: it ends with the
        current transaction, so there is nothing to put back (and nothing can run in an aborted one) """
    values = {name: str(value) for name, value in values.items() if value is not None}
    if not values or connection.vendor != 'postgresql':
        yield
        return

    previous = {} if local else {name: get_pg_setting(name) for name in values}
    _set_pg_settings(values, local)
    try:
        yield
    finally:
        if previous:
            _set_pg_settings(previous, local=False)


@contextlib.contextmanager
def advisory_lock(name: str, key: int, shared: bool = False):
    """ Session-level Postgres advisory lock on (name, key), waiting for it if another connection holds it.
        Any number of connections can hold it shared at once, but not while another holds it exclusively.
        Not tied to a transaction, so it can be held across work that commits as it goes; a connection that
        dies releases it, so a lost worker never leaves it held """
    suffix = "_shared" if shared else ""
    with connection.cursor() as cursor:
        cursor.execute(f"SELECT pg_advisory_lock{suffix}(hashtext(%s), %s)", [name, key])
    try:
        yield
    finally:
        with connection.cursor() as cursor:
            cursor.execute(f"SELECT pg_advisory_unlock{suffix}(hashtext(%s), %s)", [name, key])


def query_was_cancelled(e: OperationalError) -> bool:
    """ pg_cancel_backend and statement_timeout both surface as OperationalError wrapping QueryCanceled """
    return isinstance(e.__cause__, psycopg.errors.QueryCanceled)


def get_table_row_estimates(table_names: Optional[Iterable[str]] = None) -> dict[str, int]:
    """ {table: planner row estimate} from pg_class for tables and partitioned tables - all of them, or just
        table_names. -1 means the table has never been vacuumed or analyzed. An inheritance parent only
        counts its own rows, not its children's """
    sql = "SELECT relname, reltuples::bigint FROM pg_class WHERE relkind IN ('r', 'p')"
    params = []
    if table_names is not None:
        sql += " AND relname = ANY(%s)"
        params.append(list(table_names))
    with connection.cursor() as cursor:
        cursor.execute(sql, params)
        return dict(cursor.fetchall())


def get_queryset_row_estimate(qs: QuerySet) -> int:
    """ The planner's row estimate for a queryset, without running it - cheap where count() would scan """
    sql, params = qs.query.sql_with_params()
    with connection.cursor() as cursor:
        cursor.execute(f"EXPLAIN (FORMAT JSON) {sql}", params)
        plan = cursor.fetchone()[0]
    if isinstance(plan, str):
        plan = json.loads(plan)
    return int(plan[0]["Plan"]["Plan Rows"])


def iter_ordered_batches(qs: QuerySet[M], batch_size: int = 1000) -> Iterator[QuerySet[M]]:
    """ qs's rows in its order, as querysets of at most batch_size rows: the ordered pks are read first, then
        each batch by pk (#2867).

        Use this rather than QuerySet.iterator() for anything that reads a whole large queryset while doing
        slow work per row, such as an export. In autocommit iterator() declares a WITH HOLD cursor, which
        Postgres materialises (the whole sorted result, every column) to a temp file before the first row,
        then holds a connection until the caller finishes. Here only the pks are sorted and nothing stays
        open between batches. Rows deleted after the pks are read are skipped, and edited rows show their
        new values.

        A queryset of model objects has its filters applied once, by the pk query: each batch is fetched by pk
        alone, with qs's select_related, prefetches, only/defer and annotations on the model's own columns, and
        each object comes back once, even if it no longer matches the filters. Anything else (values(), an
        annotation through a join) is fetched with qs's filters, which can decide what a column holds - a
        values() column through a reverse FK has a row per related row the filters keep. Apply values() to qs
        rather than to the batches, so the filters stay. """
    ordering = list(qs.query.order_by or qs.model._meta.ordering)
    pk_names = {"pk", qs.model._meta.pk.attname}
    if not any(isinstance(o, str) and o.lstrip("-") in pk_names for o in ordering):
        ordering.append("pk")  # batches are re-sorted, so ties have to break the same way each time
    qs = qs.order_by(*ordering)
    # A multi-valued join repeats a pk: fetch it in one batch, which returns its rows as qs would
    pks = dict.fromkeys(qs.values_list("pk", flat=True))
    if (batch_qs := _unfiltered_objects(qs)) is None:
        batch_qs = qs
    for batch in batched(pks, batch_size):
        yield batch_qs.filter(pk__in=batch)


def _unfiltered_objects(qs: QuerySet[M]) -> Optional[QuerySet[M]]:
    """ qs without its filters, for fetching objects qs already matched by pk, or None if qs is more than
        filtered model objects. An annotation on the model's own columns is kept (Guardian's
        get_objects_for_user annotates str_pk, the pk as text, to filter on) """
    query = qs.query
    if qs._iterable_class is not ModelIterable or query.extra or query.combinator:
        return None
    if not all(_on_own_columns(expression, query.base_table) for expression in query.annotation_select.values()):
        return None
    if any(isinstance(o, str) and o.lstrip("-") in query.annotations for o in query.order_by):
        return None
    unfiltered_qs = qs.model._base_manager.order_by(*query.order_by)
    for name, expression in query.annotation_select.items():
        unfiltered_qs.query.add_annotation(expression, name)
    unfiltered_qs.query.select_related = query.select_related
    unfiltered_qs.query.deferred_loading = query.deferred_loading
    unfiltered_qs._prefetch_related_lookups = qs._prefetch_related_lookups
    return unfiltered_qs


def _on_own_columns(expression, table_alias: str) -> bool:
    """ An expression of the table's columns and constants, e.g. Cast("pk") - no join, subquery or aggregate """
    return all(isinstance(e, Col) and e.alias == table_alias
               or isinstance(e, Value)
               or (isinstance(e, Func) and not e.contains_aggregate)
               for e in expression.flatten())


def iter_ordered(qs: QuerySet[M], batch_size: int = 1000) -> Iterator[M]:
    """ qs's objects in its order, read in batches by pk (@see iter_ordered_batches) """
    return chain.from_iterable(iter_ordered_batches(qs, batch_size))


def get_postgresql_version() -> str:
    # Few ways to get this, but we'll go with the simpler one:
    # SHOW server_version - '14.12 (Ubuntu 14.12-0ubuntu0.22.04.1)'
    # select version() - 'PostgreSQL 14.12 (Ubuntu 14.12-0ubuntu0.22.04.1) on x86_64-pc-linux-gnu, compiled by gcc (Ubuntu 11.4.0-1ubuntu1~22.04) 11.4.0, 64-bit'
    with connection.cursor() as cursor:
        cursor.execute('SHOW server_version')
        version = cursor.fetchone()[0]
    return version


@contextlib.contextmanager
def render_empty_result_set_sql():
    """ Django short circuits provably empty predicates (eg "pk__in=[]") by raising EmptyResultSet during
        compilation, so there's no SQL to look at. For debugging we want to see the query anyway, so compile
        those to equivalent SQL that matches nothing.

        Patches are global for the duration - a concurrent query that would have short circuited runs the
        (still empty) SQL instead. """

    def _in_process_rhs(self, compiler, connection_):
        if self.rhs_is_direct_value() and not [r for r in self.rhs if r is not None]:
            return "(NULL)", []
        return original_in_process_rhs(self, compiler, connection_)

    def _nothing_as_sql(*_args, **_kwargs):
        return "0 = 1", []

    original_in_process_rhs = In.process_rhs
    original_nothing_as_sql = NothingNode.as_sql
    In.process_rhs = _in_process_rhs
    NothingNode.as_sql = _nothing_as_sql
    try:
        yield
    finally:
        In.process_rhs = original_in_process_rhs
        NothingNode.as_sql = original_nothing_as_sql


def queryset_to_sql(queryset: QuerySet, pretty=False) -> str:
    """ The SQL a queryset runs, with its params bound - str(queryset.query) leaves them unquoted,
        so isn't valid SQL: https://code.djangoproject.com/ticket/17741  """

    query, params = queryset.query.sql_with_params()
    # Binds the params client side without running anything
    query_sql = mogrify(query, params, connection)

    if pretty:
        query_sql = sqlparse.format(query_sql, reindent=True, keyword_case='upper')

    if queryset.query.has_select_fields:
        assert query_sql.upper().startswith("SELECT"), "Select query startswith SELECT"

    return query_sql


@timed_cache(ttl=DAY_SECS)
def get_select_from_where_parts_str(sql_str: str) -> tuple[str, str, str]:
    parsed = sqlparse.parse(sql_str)
    tokens = parsed[0].tokens
    from_token_index = None
    where_token_index = None

    for i, token in enumerate(tokens):
        if token.is_keyword:
            if token.value.upper() == "FROM":
                from_token_index = i
        elif isinstance(token, sqlparse.sql.Where):
            where_token_index = i

    if where_token_index is None:
        where_token_index = len(tokens)

    select_statement = sqlparse.sql.Statement(tokens[:from_token_index])
    from_statement = sqlparse.sql.Statement(tokens[from_token_index:where_token_index])
    where_statement = sqlparse.sql.Statement(tokens[where_token_index:])
    return str(select_statement), str(from_statement), str(where_statement)


def get_queryset_select_from_where_parts(qs: QuerySet) -> tuple[str, str, str]:
    """ Returns (select, from, where) """
    sql_str = queryset_to_sql(qs)
    return get_select_from_where_parts_str(sql_str)


def get_cursor_column_names(cursor):
    return [col[0] for col in cursor.description]


def dictfetchall(cursor, column_names: Optional[Iterable[str]] = None) -> list[dict]:
    if column_names is None:
        column_names = get_cursor_column_names(cursor)

    return [dict(list(zip(column_names, row))) for row in cursor.fetchall()]


# From http://code.activestate.com/recipes/137270-use-generators-for-fetching-large-db-record-sets/
def iter_db_results(cursor, array_size=1000):
    """ An iterator that uses fetchmany to keep memory usage down """
    while True:
        results = cursor.fetchmany(array_size)
        if not results:
            break
        yield from results


def sql_delete_qs(qs, batch_size: Optional[int] = None) -> int:
    """ ** WARNING DANGEROUS ***
        A way to perform deletes in batches, in the DB
        returns rows deleted """

    pk_qs = qs.values_list("pk", flat=True)
    meta = qs.model._meta
    if batch_size:
        limit = f"LIMIT {int(batch_size)}"
    else:
        limit = ""

    sql = f"DELETE FROM {meta.db_table} where {meta.pk.name} in ({queryset_to_sql(pk_qs)} {limit})"
    total_rowcount = 0
    rowcount = True
    while rowcount:
        _, rowcount = run_sql(sql)
        total_rowcount += rowcount
    return total_rowcount


def postgres_arrays(array):
    return "{%s}" % ','.join([str(s) if s is not None else "NULL" for s in array])


def postgres_array_quote(value: str) -> str:
    """ A text element for postgres_arrays: double quoted, with backslash and double quote escaped
        (https://www.postgresql.org/docs/current/arrays.html#ARRAYS-IO) """
    escaped = value.replace('\\', '\\\\').replace('"', '\\"')
    return f'"{escaped}"'


TX = TypeVar('TX')


class ChoicesMixin(Generic[TX]):
    """
    While IntegerField, TextField and CharField all allow choices, they'll still return an integer or string.
    TextChoices or IntegerChoices allow you to add additional methods, so using one of the concrete implementations
    below will give you an instance of the actual Choices instead of the raw string or integer value.

    Lastly you just need to provide the type and if you don't provide choices, they'll be taken from the type

    PyCharm isn't smart enough to work out the expected type, so just add the type hint after declaring using this in a model
    """

    def __init__(self, choices_type: type[TX], *args, **kwargs):
        if "choices" not in kwargs:
            kwargs["choices"] = choices_type.choices
        self.choices_type = choices_type
        super().__init__(*args, **kwargs)

    def deconstruct(self):
        name, path, args, kwargs = super().deconstruct()
        kwargs["choices_type"] = self.choices_type
        return name, path, args, kwargs

    @property
    def non_db_attrs(self):
        return super().non_db_attrs + ("choices_type",)

    def from_db_value(self, value, expression, connection) -> Optional[TX]:
        if value is not None:
            return self.choices_type(value)
        return None


T2 = TypeVar('T2', bound=TextChoices)


class TextFieldChoices(ChoicesMixin[T2], models.TextField):
    pass


T4 = TypeVar('T4', bound=IntegerChoices)


class IntegerFieldChoices(ChoicesMixin[T4], models.IntegerField):
    pass
