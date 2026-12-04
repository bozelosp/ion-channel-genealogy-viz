type NodeId = string | number;

interface DatedNode {
  id: NodeId;
  original_model?: { Year?: unknown; unique_modelDB_mod_id?: unknown };
}

interface SimilarityLink {
  source: NodeId | { id: NodeId };
  target: NodeId | { id: NodeId };
  weight?: number;
  value?: number;
}

export function totalCopies(node: { identical_models?: unknown[]; num_of_identicals?: number }): number {
  return 1 + (node.identical_models?.length ?? node.num_of_identicals ?? 0);
}

export function recordedYear(node: DatedNode): number | undefined {
  const value = node.original_model?.Year;
  const year = typeof value === 'string' && /^\d{4}$/.test(value) ? Number(value) : value;
  return typeof year === 'number' && Number.isInteger(year) && year >= 1900 ? year : undefined;
}

export function earliestDatedNodes<T extends DatedNode>(nodes: readonly T[]): T[] {
  let earliest = Infinity;
  const origins: T[] = [];
  for (const node of nodes) {
    const year = recordedYear(node);
    if (year === undefined || year > earliest) continue;
    if (year < earliest) {
      earliest = year;
      origins.length = 0;
    }
    origins.push(node);
  }
  return origins;
}

function endpointId(endpoint: SimilarityLink['source']): string {
  return String(typeof endpoint === 'object' ? endpoint.id : endpoint);
}

/** Build adjacency on the first comparison, then reuse it across filters and node selections. */
export function incidentLinkLookup(links: readonly SimilarityLink[]) {
  let index: Map<string, SimilarityLink[]> | undefined;
  return (nodeId: NodeId): readonly SimilarityLink[] => {
    if (!index) {
      index = new Map<string, SimilarityLink[]>();
      for (const link of links) {
        const source = endpointId(link.source);
        const target = endpointId(link.target);
        for (const id of source === target ? [source] : [source, target]) {
          const incident = index.get(id);
          if (incident) incident.push(link);
          else index.set(id, [link]);
        }
      }
    }
    return index.get(String(nodeId)) ?? [];
  };
}

export function mostSimilarEarlierNeighbor<T extends DatedNode>(
  node: T,
  links: readonly SimilarityLink[],
  nodesById: ReadonlyMap<string, T>,
  visibleIds: ReadonlySet<string>,
  minimumSimilarity: number,
): T | undefined {
  const year = recordedYear(node);
  if (year === undefined) return undefined;
  const id = String(node.id);
  let best: T | undefined;
  let bestWeight = -Infinity;
  let bestYear = Infinity;
  let bestId = '';
  for (const link of links) {
    const source = endpointId(link.source);
    const target = endpointId(link.target);
    if (source !== id && target !== id) continue;
    const otherId = source === id ? target : source;
    const weight = link.weight ?? link.value;
    if (weight === undefined || !Number.isFinite(weight) || weight < minimumSimilarity || !visibleIds.has(otherId)) continue;
    const other = nodesById.get(otherId);
    if (!other) continue;
    const otherYear = recordedYear(other);
    if (otherYear === undefined || otherYear >= year) continue;
    const scientificId = String(other.original_model?.unique_modelDB_mod_id ?? other.id);
    if (weight > bestWeight || (weight === bestWeight &&
        (otherYear < bestYear || (otherYear === bestYear && scientificId < bestId)))) {
      best = other;
      bestWeight = weight;
      bestYear = otherYear;
      bestId = scientificId;
    }
  }
  return best;
}
