import test from 'node:test';
import assert from 'node:assert/strict';
import { lint } from './lint-writing.mjs';
test('flags common Italian and English prose patterns',()=>{
  const results=lint("In un mondo in continua evoluzione.\nIt's not just a tool, but a revolution.\nA thought — another thought.");
  assert.deepEqual(results.map(x=>x.rule),['generic-opener','contrast-review','em-dash']);
});
test('preserves metadata, fenced code, inline code, links, quotations and date ranges',()=>{
  const source=['---','title: "Let that sink in"','---','```js','const x = "Let that sink in";','```','Use `Let that sink in` and [link](https://example.test/—).','> Let that sink in','2027–2050'].join('\n');
  assert.equal(lint(source).length,0);
});
test('ordinary contrast is advisory and lint does not change text',()=>{
  const source='Non è solo un test, ma una verifica.';
  assert.equal(lint(source)[0].rule,'contrast-review');
});
