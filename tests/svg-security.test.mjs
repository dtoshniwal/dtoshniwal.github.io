import assert from "node:assert/strict";
import { createRequire } from "node:module";
import test from "node:test";
import { parse, stringify } from "css-what";
import sharp from "sharp";
import { optimize } from "svgo";

const require = createRequire(import.meta.url);
const { icons } = require("@iconify-json/mdi/icons.json");

test("deeply nested selectors parse and serialize without stack overflow", () => {
	const selector = `${":is(".repeat(10000)}rect${")".repeat(10000)}`;
	assert.equal(stringify(parse(selector)), selector);
});

test("serialized selector names cannot inject CSS rules", () => {
	const name = "rect}body{color:red";
	const serialized = stringify([[{ type: "tag", name, namespace: null }]]);
	assert.equal(serialized, "rect\\}body\\{color\\:red");
	assert.equal(parse(serialized)[0][0].name, name);
});

test("updated selectors preserve styled SVGs and the site's icons", async () => {
	const inputs = [
		`<svg xmlns="http://www.w3.org/2000/svg" width="24" height="24">
		<style>g > rect.paint { fill: #ff0000 } circle[data-color="blue"] { fill: #0000ff }</style>
		<g><rect class="paint" x="1" y="1" width="8" height="8"/></g>
		<circle data-color="blue" cx="17" cy="17" r="4"/></svg>`,
		...["rss", "github", "chevron-right"].map(
			(name) =>
				`<svg xmlns="http://www.w3.org/2000/svg" width="24" height="24" viewBox="0 0 24 24">${icons[name].body}</svg>`,
		),
	];
	for (const input of inputs) {
		const output = optimize(input).data;
		const render = (svg) => sharp(Buffer.from(svg)).ensureAlpha().raw().toBuffer();
		assert.deepEqual(await render(output), await render(input));
	}
});

test("SVG script removal handles executable links and foreign HTML", () => {
	const input = `<svg xmlns="http://www.w3.org/2000/svg" xmlns:s="http://www.w3.org/2000/svg">
	<script>alert(1)</script><s:a href="java&#9;script:alert(1)"><rect width="2" height="2"/></s:a>
	<foreignObject><div xmlns="http://www.w3.org/1999/xhtml" onclick="alert(1)">text</div></foreignObject></svg>`;
	const output = optimize(input, { plugins: ["removeScripts"] }).data;
	assert.doesNotMatch(output, /alert\(1\)|onclick|<script/i);
});
